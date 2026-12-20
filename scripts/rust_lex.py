"""Small Rust lexer for the layout and dependency gates.

No syn, no third-party code: a tokenizer that drops comments and keeps string
literals as single tokens, plus the few token-level analyses the gates need.
It does not parse Rust; it never has to, because the authoritative ownership
check is rustc's own dep-info (scripts/build_check.py). These checks give early,
precise diagnostics and close the macro escapes that dep-info cannot see
(macro-generated items that collide with helper exports).

tokenize(text) -> [Tok(kind, value, line)]
  ident     identifier or keyword; raw identifiers lose their r# prefix and
            carry raw=True (so r#mod is an identifier, not the keyword)
  punct     one punctuation character, or '::', '=>', '->'
  str       string literal of any flavour; value = body as written
  char, num, lifetime
Comments of every kind, including doc comments, are dropped.
"""
from collections import namedtuple

Tok = namedtuple("Tok", "kind value line raw", defaults=(False,))
OPEN = {"(": ")", "[": "]", "{": "}"}
CLOSE = {v: k for k, v in OPEN.items()}
INCLUDE_MACROS = frozenset(("include", "include_str", "include_bytes"))
ITEM_KW = frozenset(("fn", "const", "static", "struct", "enum", "trait", "type", "mod", "union"))
QUALIFIERS = frozenset(("const", "async", "unsafe", "safe", "extern", "default"))


class LexError(Exception):
    pass


def _id_start(c):
    return c == "_" or c.isalpha()


def _id_cont(c):
    return c == "_" or c.isalnum()


def tokenize(text):
    toks = []
    i, n, line = 0, len(text), 1
    while i < n:
        c = text[i]
        if c == "\n":
            line += 1
            i += 1
            continue
        if c.isspace():
            i += 1
            continue
        if text.startswith("//", i):
            j = text.find("\n", i)
            i = n if j < 0 else j
            continue
        if text.startswith("/*", i):
            depth, j = 1, i + 2
            while j < n and depth:
                if text.startswith("/*", j):
                    depth, j = depth + 1, j + 2
                elif text.startswith("*/", j):
                    depth, j = depth - 1, j + 2
                else:
                    j += 1
            if depth:
                raise LexError("unterminated block comment at line %d" % line)
            line += text.count("\n", i, j)
            i = j
            continue
        # raw strings: r"..", r#".."#, br, cr
        j = i
        if text[j] in "bc" and j + 1 < n and text[j + 1] == "r":
            j += 1
        if text[j] == "r" and j + 1 < n and text[j + 1] in '#"':
            k = j + 1
            while k < n and text[k] == "#":
                k += 1
            if k < n and text[k] == '"':
                close = '"' + "#" * (k - j - 1)
                e = text.find(close, k + 1)
                if e < 0:
                    raise LexError("unterminated raw string at line %d" % line)
                toks.append(Tok("str", text[k + 1:e], line))
                line += text.count("\n", i, e)
                i = e + len(close)
                continue
        # strings: "..", b"..", c".."
        j = i + 1 if c in "bc" and i + 1 < n and text[i + 1] == '"' else i
        if text[j] == '"':
            k = j + 1
            while k < n and text[k] != '"':
                k += 2 if text[k] == "\\" else 1
            if k >= n:
                raise LexError("unterminated string at line %d" % line)
            toks.append(Tok("str", text[j + 1:k], line))
            line += text.count("\n", i, k)
            i = k + 1
            continue
        # char literals, byte chars and lifetimes
        j = i + 1 if c == "b" and i + 1 < n and text[i + 1] == "'" else i
        if text[j] == "'":
            if j + 1 < n and text[j + 1] == "\\":
                e = text.find("'", j + 3)
                if e < 0:
                    raise LexError("unterminated char literal at line %d" % line)
                toks.append(Tok("char", text[j + 1:e], line))
                i = e + 1
                continue
            if j + 2 < n and text[j + 2] == "'":
                toks.append(Tok("char", text[j + 1], line))
                i = j + 3
                continue
            if j == i and j + 1 < n and _id_start(text[j + 1]):
                k = j + 1
                while k < n and _id_cont(text[k]):
                    k += 1
                toks.append(Tok("lifetime", text[j + 1:k], line))
                i = k
                continue
            raise LexError("stray quote at line %d" % line)
        if _id_start(c):
            j = i + 2 if text.startswith("r#", i) and i + 2 < n and _id_start(text[i + 2]) else i
            k = j
            while k < n and _id_cont(text[k]):
                k += 1
            toks.append(Tok("ident", text[j:k], line, j != i))
            i = k
            continue
        if c.isdigit():
            k = i + 1
            while k < n and (_id_cont(text[k]) or (text[k] == "." and k + 1 < n and text[k + 1].isdigit())):
                k += 1
            toks.append(Tok("num", text[i:k], line))
            i = k
            continue
        two = text[i:i + 2]
        if two in ("::", "=>", "->"):
            toks.append(Tok("punct", two, line))
            i += 2
            continue
        toks.append(Tok("punct", c, line))
        i += 1
    return toks


def match_groups(toks):
    """Map the index of every opening bracket to the index of its closing bracket."""
    m, stack = {}, []
    for i, t in enumerate(toks):
        if t.kind != "punct":
            continue
        if t.value in OPEN:
            stack.append(i)
        elif t.value in CLOSE:
            if not stack or toks[stack[-1]].value != CLOSE[t.value]:
                raise LexError("unbalanced %r at line %d" % (t.value, t.line))
            m[stack.pop()] = i
    if stack:
        raise LexError("unclosed %r at line %d" % (toks[stack[-1]].value, toks[stack[-1]].line))
    return m


class Source:
    """Tokens of one file with bracket matching."""

    def __init__(self, text):
        self.toks = tokenize(text)
        self.match = match_groups(self.toks)

    def is_p(self, i, v):
        return 0 <= i < len(self.toks) and self.toks[i].kind == "punct" and self.toks[i].value == v

    def is_id(self, i, v=None):
        return 0 <= i < len(self.toks) and self.toks[i].kind == "ident" and (v is None or self.toks[i].value == v)

    def is_kw(self, i, v):
        """The keyword v (an identifier token that is not a raw identifier)."""
        return self.is_id(i, v) and not self.toks[i].raw

    def opener(self, close):
        """Index of the opening bracket matched by the closing bracket at close."""
        if not hasattr(self, "_rev"):
            self._rev = {b: a for a, b in self.match.items()}
        return self._rev.get(close)

    def top_level(self):
        """Indices of tokens at bracket depth 0 (a group's opener is yielded, its contents skipped)."""
        i, n = 0, len(self.toks)
        while i < n:
            yield i
            if self.toks[i].kind == "punct" and self.toks[i].value in OPEN:
                i = self.match[i] + 1
            else:
                i += 1

    # ------------------------------------------------------------------ analyses

    def include_uses(self):
        """Lines that invoke or name include!/include_str!/include_bytes!: a call, or any
        mention inside a `use` declaration (an alias such as `use std::include as inc`)."""
        out = []
        use_end = -1
        for i, t in enumerate(self.toks):
            if t.kind == "ident" and t.value == "use" and i > use_end:
                j = i
                while j < len(self.toks) and not self.is_p(j, ";"):
                    j += 1
                use_end = j
            if t.kind == "ident" and t.value in INCLUDE_MACROS and (self.is_p(i + 1, "!") or i < use_end):
                out.append((t.line, t.value))
        return out

    def attributes(self):
        """(start index, end index) of every attribute's bracket group: #[..] and #![..]."""
        out = []
        for i, t in enumerate(self.toks):
            if t.kind == "punct" and t.value == "#":
                j = i + 2 if self.is_p(i + 1, "!") else i + 1
                if self.is_p(j, "["):
                    out.append((j, self.match[j]))
        return out

    def path_attributes(self):
        """Lines of attributes that set a module path anywhere inside them, also
        through cfg_attr: an identifier `path` followed by `=`."""
        out = []
        for a, b in self.attributes():
            for k in range(a + 1, b):
                if self.is_id(k, "path") and self.is_p(k + 1, "="):
                    out.append(self.toks[k].line)
                    break
        return out

    def macro_rules(self):
        """[(name, line, body start, body end)] for every macro_rules! definition."""
        out = []
        for i, t in enumerate(self.toks):
            if t.kind == "ident" and t.value == "macro_rules" and self.is_p(i + 1, "!"):
                name = self.toks[i + 2].value if self.is_id(i + 2) else "?"
                b = i + 3 if self.is_id(i + 2) else i + 2
                if b < len(self.toks) and b in self.match:
                    out.append((name, t.line, b, self.match[b]))
                else:
                    out.append((name, t.line, b, b))
        return out

    def mod_in_range(self, a, b):
        return [self.toks[k].line for k in range(a, b) if self.is_kw(k, "mod")]

    def macro_invocations(self):
        """[(macro path, group start, group end)] for every macro invocation
        `path!(..)`, `path![..]`, `path!{..}` at any depth (not macro_rules!)."""
        out = []
        for i, t in enumerate(self.toks):
            if t.kind != "ident" or t.value == "macro_rules" or not self.is_p(i + 1, "!"):
                continue
            g = i + 2
            if not (g < len(self.toks) and g in self.match):
                continue
            s = i
            while self.is_p(s - 1, "::") and self.is_id(s - 2):
                s -= 2
            out.append(("".join(self.toks[k].value for k in range(s, i + 1)), g, self.match[g]))
        return out

    def outer_attributes(self, k):
        """Outer attributes (#[..]) before the item whose keyword or visibility
        starts at k, as lists of token values (without the brackets)."""
        j = k - 1
        out = []
        while self.is_p(j, "]"):
            a = self.opener(j)
            if a is None or not self.is_p(a - 1, "#"):
                break
            out.append([self.toks[x].value for x in range(a + 1, j)])
            j = a - 2
        return out

    def mod_items(self):
        """Every `mod` keyword outside macro_rules! bodies:
        [dict(line, name, path, inline, macro, attrs)]. path is the module path
        inside the file (enclosing inline modules, then the name); macro is the
        invoked macro when the token lies inside a macro invocation's group."""
        bodies = [(a, b) for _, _, a, b in self.macro_rules()]
        calls = self.macro_invocations()
        found = []
        for k, t in enumerate(self.toks):
            if not self.is_kw(k, "mod") or any(a < k < b for a, b in bodies):
                continue
            inside = [name for name, a, b in calls if a < k < b]
            name = self.toks[k + 1].value if self.is_id(k + 1) else "?"
            inline = self.is_p(k + 2, "{")
            start = k
            if self.is_p(k - 1, ")") and self.opener(k - 1) is not None and self.is_kw(self.opener(k - 1) - 1, "pub"):
                start = self.opener(k - 1) - 1
            elif self.is_kw(k - 1, "pub"):
                start = k - 1
            found.append(dict(k=k, line=t.line, name=name, inline=inline,
                              end=self.match[k + 2] if inline else k + 2,
                              macro=inside[-1] if inside else None, attrs=self.outer_attributes(start)))
        for it in found:
            encl = sorted((o["k"], o["name"]) for o in found if o["inline"] and o["k"] + 2 < it["k"] < o["end"])
            it["path"] = [n for _, n in encl] + [it["name"]]
        return found

    def defined_names(self):
        """[(name, line, keyword)] for every item definition at any depth and
        with any visibility: fn (free and associated), const, static, struct,
        enum, union, trait, type, and macro_rules! names."""
        out = []
        kws = ("fn", "const", "static", "struct", "enum", "union", "trait", "type")
        for k, t in enumerate(self.toks):
            if t.kind != "ident" or t.raw:
                continue
            if t.value == "macro_rules" and self.is_p(k + 1, "!") and self.is_id(k + 2):
                out.append((self.toks[k + 2].value, t.line, "macro_rules"))
                continue
            if t.value not in kws:
                continue
            if t.value == "const" and (self.is_p(k - 1, "*") or self.is_id(k - 1, "raw")):
                continue  # *const T, &raw const place
            j = k + 1
            if t.value == "static" and self.is_kw(j, "mut"):
                j += 1
            if t.value == "const" and self.is_id(j) and self.toks[j].value in ("fn", "unsafe", "async", "extern"):
                continue  # const fn: the fn keyword names it
            if self.is_id(j) and self.toks[j].value != "_":
                out.append((self.toks[j].value, t.line, t.value))
        return out

    def item_macro_calls(self):
        """[(path, line)] for macro invocations in item position at depth 0
        (they can expand to public items)."""
        out = []
        top = list(self.top_level())
        pos = {i: n for n, i in enumerate(top)}
        for i in top:
            if not (self.is_id(i) and self.is_p(i + 1, "!") and (i + 2) in self.match):
                continue
            # walk back over a path a::b::m
            s = i
            while self.is_p(s - 1, "::") and self.is_id(s - 2):
                s -= 2
            if self.is_p(s - 1, "::"):
                s -= 1
            n = pos.get(s)
            prev = self.toks[top[n - 1]] if n else None
            # top_level() yields a group's opener and skips the rest, so an item
            # that follows a block or an attribute sees '{' or '[' before it
            if prev is None or (prev.kind == "punct" and prev.value in (";", "{", "[")):
                out.append(("".join(self.toks[k].value for k in range(s, i + 1)), self.toks[i].line))
        return out

    def pub_items(self):
        """Public names defined or re-exported at depth 0: ([(name, line)], [(glob, line)])."""
        names, globs = [], []
        top = list(self.top_level())
        for n, i in enumerate(top):
            if not self.is_id(i, "pub"):
                continue
            j = i + 1
            if self.is_p(j, "("):
                j = self.match[j] + 1
            line = self.toks[i].line
            if self.is_id(j, "use"):
                e = j + 1
                while e < len(self.toks) and not self.is_p(e, ";"):
                    e = self.match[e] + 1 if self.toks[e].kind == "punct" and self.toks[e].value in OPEN else e + 1
                for kind, v in self.use_leaves(j + 1, e, []):
                    (globs if kind == "glob" else names).append((v, line))
                continue
            if self.is_id(j, "extern") and self.is_id(j + 1, "crate"):
                k = j + 2
                name = self.toks[k].value if self.is_id(k) else None
                if self.is_id(k + 1, "as") and self.is_id(k + 2):
                    name = self.toks[k + 2].value
                if name and name != "_":
                    names.append((name, line))
                continue
            # qualifiers, then the item keyword
            while self.is_id(j) and self.toks[j].value in QUALIFIERS:
                if self.toks[j].value == "const" and not (self.is_id(j + 1) and self.toks[j + 1].value in
                                                          ("fn", "unsafe", "async", "extern", "safe")):
                    break
                j += 1
                if self.toks[j - 1].value == "extern" and j < len(self.toks) and self.toks[j].kind == "str":
                    j += 1
            if self.is_id(j) and self.toks[j].value in ITEM_KW:
                k = j + 1
                if self.toks[j].value == "static" and self.is_id(k, "mut"):
                    k += 1
                if self.is_id(k) and self.toks[k].value != "_":
                    names.append((self.toks[k].value, line))
        return names, globs

    def use_leaves(self, a, b, prefix):
        """Leaves of a use tree in toks[a:b]: [('name', visible name)] or [('glob', path)]."""
        segs, j = [], a
        while j < b:
            t = self.toks[j]
            if t.kind == "punct" and t.value == "::":
                j += 1
                continue
            if t.kind == "punct" and t.value == "*":
                return [("glob", "::".join(prefix + segs + ["*"]))]
            if t.kind == "punct" and t.value == "{":
                k = self.match[j]
                out = []
                for x, y in self.split_commas(j + 1, k):
                    out += self.use_leaves(x, y, prefix + segs)
                return out
            if t.kind == "ident" and t.value == "as":
                alias = self.toks[j + 1].value if j + 1 < b else "_"
                return [] if alias == "_" else [("name", alias)]
            if t.kind == "ident":
                segs.append(t.value)
                j += 1
                continue
            raise LexError("unexpected %r in a use declaration at line %d" % (t.value, t.line))
        full = prefix + segs
        if not full:
            return []
        last = full[-1]
        if last == "self" and len(full) > 1:
            last = full[-2]
        return [("name", last)]

    def split_commas(self, a, b):
        out, start, j = [], a, a
        while j < b:
            t = self.toks[j]
            if t.kind == "punct" and t.value in OPEN:
                j = self.match[j] + 1
                continue
            if t.kind == "punct" and t.value == ",":
                out.append((start, j))
                start = j + 1
            j += 1
        if start < b:
            out.append((start, b))
        return out

    def strings(self):
        return [(t.value, t.line) for t in self.toks if t.kind == "str"]
