"""The items of a Rust source file, for the checks of the mapping and of the equivalences.

Items(text).items maps a symbol to its definitions. A free item has its own name, an item of
an impl or trait block has `Owner::name`, a variant of an enum `Enum::Variant`, and an item of
an inline module has the path of the module in front, for example `tests::name`. The owner of
`impl Trait for Owner` is `Owner`. Like rust_lex.py, this does not parse Rust.
"""
from collections import defaultdict, namedtuple

from rust_lex import QUALIFIERS, Source

# line: of the keyword; first: of the first line of attributes or qualifiers; end: last line;
# public: any `pub`; body: token range of the braces or None; test: has the attribute #[test].
Item = namedtuple("Item", "symbol kind line first end public body test")
KINDS = frozenset(("fn", "const", "static", "struct", "enum", "union", "trait", "type", "mod"))


class Items:
    def __init__(self, text):
        self.lines = text.split("\n")
        self.src = Source(text)
        self.items = defaultdict(list)
        self._scan(0, len(self.src.toks), "", "")

    def _group_end(self, i, stop):
        """The index of the `;` or of the closing brace that ends the item at i, and its body."""
        src = self.src
        while i < stop:
            if src.is_p(i, ";"):
                return i, None
            if src.is_p(i, "{"):
                return src.match[i], (i, src.match[i])
            i = src.match.get(i, i) + 1
        return stop - 1, None

    def _start(self, k):
        """The token at which the item with its keyword at k begins, and whether it has a `pub`."""
        src, public = self.src, False
        while True:
            if src.is_id(k - 1) and src.toks[k - 1].value in QUALIFIERS:
                k -= 1
            elif src.toks[k - 1].kind == "str" and src.is_id(k - 2, "extern"):
                k -= 2
            elif src.is_kw(k - 1, "pub"):
                public, k = True, k - 1
            elif src.is_p(k - 1, ")") and src.is_kw(src.opener(k - 1) - 1, "pub"):
                public, k = True, src.opener(k - 1) - 1
            else:
                break
        while src.is_p(k - 1, "]") and src.is_p(src.opener(k - 1) - 1, "#"):
            k = src.opener(k - 1) - 1
        return max(k, 0), public

    def _owner(self, i, block):
        """The type after an optional `impl<..>` and `Trait for`."""
        src, start, depth = self.src, i + 1, 0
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
        while start < block and not src.is_id(start):
            start += 1
        while src.is_p(start + 1, "::") and src.is_id(start + 2):
            start += 2
        return src.toks[start].value if start < block else "?"

    def _scan(self, i, stop, module, owner):
        src, toks = self.src, self.src.toks
        while i < stop:
            t = toks[i]
            word = t.value if t.kind == "ident" and not t.raw else ""
            if word == "impl" or (word == "extern" and src.is_p(i + 2, "{")):
                end, body = self._group_end(i, stop)
                if word == "impl" and body:
                    self._scan(body[0] + 1, body[1], module, self._owner(i, body[0]) + "::")
                i = end + 1
            elif word == "macro_rules" and src.is_p(i + 1, "!"):
                end = src.match[i + 3]
                self._add(module + toks[i + 2].value, word, i, end, None)
                i = end + 1
            elif word in KINDS and src.is_id(i + 1) and not (
                    word == "const" and toks[i + 1].value in QUALIFIERS | {"fn"}):
                name = toks[i + 1].value
                if word in ("const", "static", "type"):
                    end, body = self._semicolon(i, stop), None
                else:
                    end, body = self._group_end(i, stop)
                self._add(module + owner + name, word, i, end, body)
                if word == "trait" and body:
                    self._scan(body[0] + 1, body[1], module, name + "::")
                elif word == "mod" and body:
                    self._scan(body[0] + 1, body[1], module + name + "::", "")
                elif word == "enum" and body:
                    self._variants(module + name + "::", *body)
                i = end + 1
            else:
                i = src.match.get(i, i) + 1

    def _semicolon(self, i, stop):
        while i < stop and not self.src.is_p(i, ";"):
            i = self.src.match.get(i, i) + 1
        return min(i, stop - 1)

    def _variants(self, prefix, a, b):
        src, j, fresh = self.src, a + 1, True
        while j < b:
            if fresh and src.is_id(j):
                self._add(prefix + src.toks[j].value, "variant", j, j, None)
                fresh = False
            elif src.is_p(j, ","):
                fresh = True
            j = src.match.get(j, j) + 1

    def _add(self, symbol, kind, k, end, body):
        toks = self.src.toks
        start, public = (k, False) if kind == "variant" else self._start(k)
        attributes = self.src.outer_attributes(start) + self._attributes(start, k)
        test = any(a[-1:] == ["test"] for a in attributes)
        self.items[symbol].append(
            Item(symbol, kind, toks[k].line, toks[start].line, toks[end].line, public, body, test))

    def _attributes(self, start, k):
        src, out = self.src, []
        while start < k and src.is_p(start, "#"):
            end = src.match[start + 1]
            out.append([src.toks[x].value for x in range(start + 2, end)])
            start = end + 1
        return out

    def comments(self, item):
        """The comment lines that directly precede an item or its attributes."""
        out, n = [], item.first - 2
        while n >= 0 and (self.lines[n].strip().startswith("//") or self.lines[n].strip().startswith("#[")):
            out.append(self.lines[n].strip())
            n -= 1
        for line in self.lines[item.first - 1:item.line - 1]:
            if line.strip().startswith("//"):
                out.append(line.strip())
        return out

    def uses(self, name):
        """Token indices at which an identifier occurs."""
        return [i for i, t in enumerate(self.src.toks) if t.kind == "ident" and t.value == name]
