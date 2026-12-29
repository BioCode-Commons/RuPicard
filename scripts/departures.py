"""Functions that leave the structure of their Java method, and layout/departures.tsv, which judges them.

A sign is something in the body of a Rust function that its Java method does not explain:
  thread, cache, unstable, search, blocks, retain
                 a word that stands for threads and locks, for values kept for later, for a sort that is
                 not stable, for a search in sorted data or in bytes, for work on blocks of an array, for
                 the removal of elements
  library:NAME   a call of a function of RuHTSJDK that HTSJDK lacks
  loop           a loop in a function that no Java method is mapped to
  more-loops, fewer-loops
                 a mapped function has more loops than its Java method, or fewer and no iterator in their place
  short          a mapped function has less than half the lines of its Java method
  none           no sign: a function that no Java method is mapped to. If a file has such a row, each function in it
                 that no Java method is mapped to needs a row

Signs are found by words. They cannot show that a body has the structure of the Java method, but a new
departure of these kinds needs a row, and a row whose signs have changed has to be looked at again.

Rows of layout/departures.tsv: the Rust file, the symbol, its signs, the verdict and the reason.
  entry     the entries of docs/EQUIVALENCES.md that the reason names say why the result is the same
  part      the function has a part of the Java methods whose symbols the reason names, in their order
  own       no method of Picard has this code. The reason says what it must satisfy
  harmless  the result is that of the Java method for the reason given
  restore   the structure of the Java method should come back
  open      not judged yet; the reason names what has to happen first
"""
import csv
import re

from rust_items import Items

WORDS = {
    "thread": r"spawn|mpsc|channel|sync_channel|Ordered|parallelism|Mutex|RwLock|Atomic\w+|Condvar",
    "cache": r"OnceLock|OnceCell|LazyLock|LazyCell|thread_local|cache|cached|\w+_cache|memo",
    "unstable": r"sort_unstable\w*|select_nth\w*",
    "search": r"binary_search\w*|partition_point|memchr\w*|memmem",
    "blocks": r"chunks|chunks_exact|as_chunks|first_chunk|chunk_by|array_chunks|split_at_mut",
    "retain": r"retain\w*|dedup\w*|swap_remove",
}
LOOPS = {"for", "while", "loop"}
# Methods and functions that can stand for a loop of Java.
ITERATORS = set("""all any bytes chars clear collect contains copy_from_slice count drain encode_utf16 eq extend
extend_from_slice fill filter filter_map find flat_map flatten fold for_each into_iter iter iter_mut join keys last lines map
max min position repeat resize retain skip split starts_with sum to_vec try_fold try_for_each values values_mut zip""".split())
# Functions of the library that only read, make or convert a value.
ORDINARY = set("""as_deref as_slice as_str class_of contains_key file_uri from_read get_mut get_ref illegal_argument into_keys
is_empty java_class java_hash local_path null_pointer put_all with_capacity without_message""".split())
# Not `pub(super)` and `pub(crate)`.
CALLABLE = re.compile(r"\bpub (?:const |async )*fn\b")
VERDICTS = ("entry", "part", "own", "harmless", "restore", "open")


def java_loops(path):
    """The loops of Java methods: {(file, first line): count}. Streams and forEach count too."""
    with path.open(encoding="utf-8", newline="") as table:
        return {(row["java_file"], row["begin"]): int(row["loops"]) for row in csv.DictReader(table, delimiter="\t")}


def functions(items):
    """The functions of a file with a body, without tests."""
    tests = [i for found in items.items.values() for i in found if i.kind == "mod" and "test" in i.symbol]
    return [i for found in items.items.values() for i in found
            if i.kind == "fn" and i.body and not i.test and not any(m.line <= i.line <= m.end for m in tests)]


def library_names(files, source):
    """The names that only the library has, of the functions that this repository can call."""
    names = set()
    for path, text in files.items():
        if path.startswith(source) and path.endswith(".rs"):
            items = Items(text)
            for symbol, found in items.items.items():
                name = symbol.rsplit("::", 1)[-1]
                if "_" in name and name.islower() and "tests" not in symbol and any(
                        i.kind == "fn" and CALLABLE.search(items.lines[i.line - 1]) for i in found):
                    names.add(name)
    return names - ORDINARY


def signs(tree, methods, files, loops, library):
    """{(path, symbol): the signs of the function}."""
    mapped = {}
    for row in methods:
        parts = [(files[row["java_file"]], symbol) for symbol in row["rust_symbol"].split("+")]
        for part in parts:
            mapped[part] = (row, parts)
    found, bodies = {}, {}
    for path in tree.code():
        if not path.startswith("crates/core/src/"):
            continue
        items = tree.items(path)
        own = functions(items)
        names = {item.symbol.rsplit("::", 1)[-1] for item in own}
        for item in own:
            a, b = item.body
            tokens = items.src.toks[a:b + 1]
            words = [t.value for t in tokens if t.kind == "ident"]
            bodies.setdefault((path, item.symbol), []).append((words, item.end - item.line + 1))
            out = {sign for sign, pattern in WORDS.items() if any(re.fullmatch(pattern, w) for w in words)}
            out |= {"library:" + t.value for j, t in enumerate(tokens, a) if t.kind == "ident" and t.value in library
                    and t.value not in names and items.src.is_p(j + 1, "(")}
            if (path, item.symbol) not in mapped and LOOPS & set(words):
                out.add("loop")
            found.setdefault((path, item.symbol), set()).update(out)
    for key, (row, parts) in mapped.items():
        if key != parts[0] or key not in bodies:
            continue
        words = [w for part in parts for body in bodies.get(part, ()) for w in body[0]]
        lines = sum(body[1] for part in parts for body in bodies.get(part, ()))
        java = loops.get((row["java_file"], row["begin"]), 0)
        count = sum(w in LOOPS for w in words)
        if count > java:
            found[key].add("more-loops")
        if count + sum(w in ITERATORS for w in words) < java:
            found[key].add("fewer-loops")
        java_lines = int(row["end"]) - int(row["begin"]) + 1
        if java_lines >= 12 and lines * 2.2 < java_lines:
            found[key].add("short")
    return {key: out for key, out in found.items() if out}


def check(tree, root, methods, files, library, entries):
    """Compare the table with the code. Return the number of rows for each verdict."""
    table = root / "layout/departures.tsv"
    present = signs(tree, methods, files, java_loops(root / "layout/picard-loops.tsv"), library)
    symbols = {symbol for row in methods for symbol in row["rust_symbol"].split("+")}
    mapped = {(files[row["java_file"]], symbol) for row in methods for symbol in row["rust_symbol"].split("+")}
    helpers = {(path, item.symbol) for path in tree.code() if path.startswith("crates/core/src/")
               for item in functions(tree.items(path))} - mapped
    counts, seen, judged = dict.fromkeys(VERDICTS, 0), set(), set()
    with table.open(encoding="utf-8", newline="") as rows:
        for number, row in enumerate(csv.DictReader(rows, delimiter="\t", quoting=csv.QUOTE_NONE), 2):
            place = f"layout/departures.tsv:{number}"
            key = ("crates/core/src/" + row["rust_file"], row["symbol"])
            if key in seen:
                tree.error(place, f"{row['symbol']} has two rows")
            seen.add(key)
            now = " ".join(sorted(present.get(key, ())))
            if key in helpers and row["signs"] == "none":
                judged.add(key[0])
                now = now or "none"
            if not now:
                tree.error(place, f"{row['symbol']} has no signs any more. Remove the row")
            elif now != row["signs"]:
                tree.error(place, f"{row['symbol']} now has the signs `{now}`. Judge it again")
            verdict, reason = row["verdict"], row["reason"] or ""
            if verdict not in counts:
                tree.error(place, f"the verdict is one of {', '.join(VERDICTS)}")
                continue
            counts[verdict] += 1
            if not reason:
                tree.error(place, "the reason is missing")
            if verdict == "entry":
                named = re.findall(r"\bEQ[PH]-[A-Z0-9-]*[A-Z0-9]\b", reason)
                for ident in named:
                    if ident not in entries:
                        tree.error(place, f"there is no entry {ident}")
                if not named:
                    tree.error(place, "the reason names no entry")
            elif verdict == "part":
                for symbol in reason.split(": ")[0].split(", "):
                    if symbol not in symbols:
                        tree.error(place, f"no Java method is mapped to {symbol}")
    for path, symbol in sorted(helpers - seen):
        if path in judged and (path, symbol) not in present:
            tree.error(path, f"{symbol} has no Java method and no row in layout/departures.tsv. "
                             "Name the Java method whose part it is, or say what it must satisfy")
    for (path, symbol), out in sorted(present.items()):
        if (path, symbol) not in seen:
            tree.error(path, f"{symbol} has the signs `{' '.join(sorted(out))}` and no row in layout/departures.tsv. "
                             "scripts/departures.py says what they mean")
    return counts


def coverage(tree, root, methods, files):
    """The functions of crates/core and their lines: mapped to a Java method or not, and the verdict or no sign."""
    mapped = {(files[row["java_file"]], symbol) for row in methods for symbol in row["rust_symbol"].split("+")}
    with (root / "layout/departures.tsv").open(encoding="utf-8", newline="") as rows:
        verdicts = {("crates/core/src/" + row["rust_file"], row["symbol"]): row["verdict"]
                    for row in csv.DictReader(rows, delimiter="\t", quoting=csv.QUOTE_NONE)}
    counts = {}
    for path in tree.code():
        if path.startswith("crates/core/src/"):
            for item in functions(tree.items(path)):
                key = (path, item.symbol)
                cell = counts.setdefault(("mapped" if key in mapped else "unmapped", verdicts.get(key, "no sign")), [0, 0])
                cell[0] += 1
                cell[1] += item.end - item.line + 1
    total = sum(lines for _, lines in counts.values())
    return "\n".join(f"{kind:9}{verdict:9}{number:6} functions{lines:7} lines{100 * lines / total:6.1f} %"
                     for (kind, verdict), (number, lines) in sorted(counts.items()))
