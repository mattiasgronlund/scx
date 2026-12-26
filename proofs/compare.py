#!/usr/bin/env python3
# Written for solidcorex. Apache-2.0.
"""Compares functions of `fmath` (Rust) with their proved copies (Rattle).

    compare.py [--self-test]

Exit status: 0 when the texts agree, 1 when they do not, 2 when a
file is missing. The proofs are about the Rattle texts only, so each difference is an error unless
a rule below accepts it. The comparison is of tokens: comments, layout, `pub`, the attributes of
`PLAIN` and Rattle's contracts have no effect.

Accepted differences, each one with the same bits as its result:

 1. `Real` (`MaybeNan<f64>`) is `f64`, and `Real::new`, `MaybeNan::new` and
    `f64::from_bits(r.to_bits())` give their argument. `return f64::from_bits((E).to_bits());`
    is `return E;`.
 2. A constant is its value: the names and the expressions of constants may differ.
 3. `(A..=B).contains(&x)` is `(A <= x && x <= B)`.
 4. `(C).then(|| E)` is `if C { Some(E) } else { None }`.
 5. `if A && B && let P = E && C { .. }`, with no `else`, is `if A && B { if let P = E { if C { .. } } }`.
 6. `let (p, q) = at(&T, i);` is `let [p, q] = T[i];` and, later, `let (p, q) = row(p, q);`. If the
    Rust table has `u64` entries, it is `let [p, q] = at(&T, i).map(f64::from_bits);`.
 7. `fma(a, b, c)` is `a.mul_add(b, c)`.
 8. A parameter may have another name.
 9. `two_prod_err` is its branch for processors with an FMA.
10. `f64::from(E)` is `(E) as f64`, where `E` ends with `as u32`.
11. `at(&T, i)` is `T[i]`, where the entries of the table are single `u64`.

`units.py` lists the files and the functions. A new function needs an entry there, and a rule here
only if its texts differ in a new way. Some helpers, such as `at`, `fma` and `row`, must have the
text that `units.py` gives, because the rules use it.
"""
import argparse
import functools
import multiprocessing
import os
import re
import struct
import sys

from units import UNITS

FMA = 'any(target_feature = "fma", target_arch = "aarch64", target_arch = "x86_64")'
# Attributes with no effect on a result.
PLAIN = {"inline", "cold", "must_use", "expect", "allow", "total"}
NOT_PROVED = ("`two_prod_err` without an FMA, which wasm32 uses",)


class Differs(Exception):
    """The texts do not agree, or one has a form that no rule covers."""


# Tokens: ("id", name), ("i", integer), ("f", bits of an f64), ("s", string), ("p", other).

LEX = re.compile(
    r"""(?P<skip>\s+|//[^\n]*)
    |(?P<block>/\*)
    |(?P<s>"(?:[^"\\]|\\.)*")
    |(?P<life>'[A-Za-z_]\w*(?!')|'(?:[^'\\]|\\[^u]|\\u\{[0-9a-fA-F]+\})')
    |(?P<hex>0x[0-9a-fA-F_]+)
    |(?P<f>\d[\d_]*(?:\.\d[\d_]*(?:[eE][+-]?\d+)?|[eE][+-]?\d+))
    |(?P<i>\d[\d_]*)
    |(?P<id>[^\W\d]\w*)
    |(?P<p>\.\.=|->|=>|::|&&|\|\||==|!=|<=|>=|<<|>>|\.\.|.)""",
    re.X | re.S,
)
SUFFIX = {"f64", "u64", "i64", "u32", "i32", "usize"}


def bits(x):
    return struct.unpack("<Q", struct.pack("<d", x))[0]


def real(b):
    return struct.unpack("<d", struct.pack("<Q", b))[0]


@functools.lru_cache(maxsize=64)
def lex(text):
    """The tokens of `text`, and the place of each one."""
    out, at, i = [], [], 0
    while i < len(text):
        m = LEX.match(text, i)
        kind, word, start = m.lastgroup, m[0], i
        i = m.end()
        if kind == "block":
            depth = 1
            while depth:
                n = re.compile(r"/\*|\*/").search(text, i)
                if not n:
                    raise Differs("a block comment has no end")
                depth += 1 if n[0] == "/*" else -1
                i = n.end()
            continue
        if kind == "skip":
            continue
        if kind in ("hex", "i", "f"):
            s = re.compile(r"[^\W\d]\w*").match(text, i)
            if s:
                if s[0] not in SUFFIX or kind == "f" and s[0] != "f64":
                    raise Differs(f"the number {word}{s[0]} is not known")
                i = s.end()
                kind = "f" if s[0] == "f64" else kind
            digits = word.replace("_", "")
            if kind == "f":
                tok = ("f", bits(float(digits)))
            else:
                tok = ("i", int(digits, 16 if kind == "hex" else 10))
        else:
            tok = ({"life": "p"}.get(kind, kind), word)
        out.append(tok)
        at.append((start, i))
    return tuple(out), tuple(at)


def toks(text):
    return list(lex(text)[0])


def show(ts):
    def one(t):
        return repr(real(t[1])) if t[0] == "f" else str(t[1])

    return " ".join(one(t) for t in ts)


P = {c: ("p", c) for c in ("(", ")", "[", "]", "{", "}", ",", ";", "=", "-", "&", "&&", ":", "::", "#", "->", ".")}
CLOSE = {P["("]: P[")"], P["["]: P["]"], P["{"]: P["}"]}


def word(name):
    return ("id", name)


def end(ts, i):
    """The place after the bracket group that starts at `i`."""
    stack = []
    for j in range(i, len(ts)):
        if ts[j] in CLOSE:
            stack.append(CLOSE[ts[j]])
        elif ts[j] in CLOSE.values():
            if not stack or stack.pop() != ts[j]:
                raise Differs("the brackets do not match")
            if not stack:
                return j + 1
        elif not stack:
            raise Differs(f"a bracket is missing before `{show(ts[j:j + 5])}`")
    raise Differs("a bracket has no end")


def find(ts, stop, i):
    """The first place from `i` of a token of `stop` outside all brackets."""
    while i < len(ts):
        if ts[i] in stop:
            return i
        i = end(ts, i) if ts[i] in CLOSE else i + 1
    raise Differs(f"no `{show(stop)}` found")


def split(ts, sep):
    """`ts` in parts at each `sep` outside all brackets."""
    parts, start, i = [], 0, 0
    while i < len(ts):
        if ts[i] == sep:
            parts.append(ts[start:i])
            start = i + 1
        i = end(ts, i) if ts[i] in CLOSE else i + 1
    return parts + [ts[start:]]


def starts(ts, i, text):
    want = toks(text)
    return ts[i : i + len(want)] == want


class Item:
    def __init__(self, kind, name, ts, span):
        self.kind, self.name, self.ts, self.span = kind, name, ts, span


CONTRACT = (word("requires"), word("ensures"))


def of_contract(ts, i):
    """Whether the brace at `i` opens a clause of a contract: `ensures {` or, with a name, `ensures near {`."""
    return ts[i] == P["{"] and (ts[i - 1] in CONTRACT or ts[i - 1][0] == "id" and ts[i - 2] == word("ensures"))


@functools.lru_cache(maxsize=64)
def items(text, rattle):
    """The items of a file, without attributes and `pub`. A test module is left out."""
    ts, out, i = list(lex(text)[0]), [], 0
    while i < len(ts):
        attributes = []
        while ts[i] == P["#"]:
            inner = ts[i + 1] == ("p", "!")
            j = end(ts, i + 1 + inner)
            if not inner:
                attributes.append(ts[i + 2 : j - 1])
            i = j
            if i == len(ts):
                raise Differs("a file ends after an attribute")
        if ts[i] == word("pub"):
            i = end(ts, i + 1) if ts[i + 1] == P["("] else i + 1
        start = i
        kind, name = ts[i][1], ts[i + 1][1]
        if kind == "const" and ts[i + 1] == word("fn"):
            kind, name = "fn", ts[i + 2][1]
        i = find(ts, (P[";"], P["{"]), i)
        if kind == "fn" and rattle:
            while of_contract(ts, i):
                i = find(ts, (P["{"],), end(ts, i))
        braces = ts[i] == P["{"]
        i = end(ts, i) if braces else i + 1
        if kind == "use" and braces and i < len(ts) and ts[i] == P[";"]:
            i += 1
        if toks("cfg(test)") in attributes:
            continue
        odd = [show(a) for a in attributes if a[0][1] not in PLAIN]
        out.append(Item(kind, name, ts[start:i], (start, i)))
        out[-1].odd = odd
    return tuple(out)


def one(unit, file, kind, name):
    """The only item `name` of a file."""
    found = [x for x in items(unit.text[file], file in unit.rattle) if (x.kind, x.name) == (kind, name)]
    if len(found) != 1:
        raise Differs(f"{len(found)} items `{kind} {name}`, and there must be one")
    if found[0].odd:
        raise Differs(f"`{name}` has an attribute that no rule covers: {'; '.join(found[0].odd)}")
    return found[0]


# Constants


def home(unit, file, name):
    """The file that has the constant `name` of `file`: this one, or the one of its import."""
    path = unit.imports.get(file, {}).get(name)
    return path.split("::")[-1] if path else file


class Value:
    """The value of a constant expression, with Rust's precedence for `+ - * /` and unary `-`."""

    def __init__(self, unit, file, seen=()):
        self.unit, self.file, self.seen = unit, file, seen

    def constant(self, name):
        if name in self.seen:
            raise Differs(f"the constant {name} uses itself")
        file = home(self.unit, self.file, name)
        ts = one(self.unit, file, "const", name).ts
        eq = find(ts, (P["="],), 0)
        kind = {"f64": "f", "Real": "f", "u64": "i", "u32": "i", "i32": "i"}.get(show(ts[3:eq]))
        if ts[2] != P[":"] or not kind:
            raise Differs(f"the type of the constant {name} is not known: {show(ts[:eq])}")
        inner = Value(self.unit, file, (*self.seen, name))
        inner.ts, inner.i = ts[eq + 1 : -1], 0
        v = inner.sum()
        if inner.i != len(inner.ts) or v[0] != kind:
            raise Differs(f"the constant {name} is not understood: {show(ts)}")
        return v

    def take(self, text):
        if not starts(self.ts, self.i, text):
            return False
        self.i += len(toks(text))
        return True

    def need(self, text):
        if not self.take(text):
            raise Differs(f"a constant is not understood at `{show(self.ts[self.i:self.i + 6])}`")

    def apply(self, op, a, b):
        if a[0] != b[0] or op == "/" and (a[0] == "i" or real(b[1]) == 0):
            raise Differs(f"a constant has `{op}` of values that do not agree")
        x, y = (a[1], b[1]) if a[0] == "i" else (real(a[1]), real(b[1]))
        v = {"+": lambda: x + y, "-": lambda: x - y, "*": lambda: x * y, "/": lambda: x / y}[op]()
        if a[0] == "i":
            if not 0 <= v < 1 << 64:
                raise Differs("a constant is not a u64")
            return ("i", v)
        return ("f", bits(v))

    def chain(self, ops, part):
        v = part()
        while self.i < len(self.ts) and self.ts[self.i] in [("p", o) for o in ops]:
            op = self.ts[self.i][1]
            self.i += 1
            v = self.apply(op, v, part())
        return v

    def sum(self):
        return self.chain("+-", lambda: self.chain("*/", self.atom))

    def atom(self):
        if self.take("-"):
            v = self.atom()
            if v[0] != "f":
                raise Differs("a constant is a negative integer")
            return ("f", v[1] ^ 1 << 63)
        for call in ("f64::from_bits(", "MaybeNan::new(", "("):
            if self.take(call):
                v = self.sum()
                self.need(")")
                if call.startswith("f64"):
                    if v[0] != "i":
                        raise Differs("`from_bits` has an argument that is not an integer")
                    return ("f", v[1])
                return v
        if self.take("f64::INFINITY"):
            return ("f", INFINITY)
        if self.take("f64::EPSILON"):
            return ("f", bits(2.0**-52))
        if self.i == len(self.ts):
            raise Differs("a constant has no end")
        t = self.ts[self.i]
        self.i += 1
        if t[0] == "id":
            v = self.constant(t[1])
            if self.take(".to_bits()"):
                return ("i", v[1])
            return v
        if t[0] in "if":
            return t
        raise Differs(f"a constant is not understood at `{show([t])}`")


INFINITY = 0x7FF0 << 48
LIMITS = {"INFINITY": INFINITY, "MIN_POSITIVE": 1 << 52, "MAX": INFINITY - 1}
KEYWORDS = {word(k) for k in ("return", "if", "else", "in", "match", "let")}


def values(unit, file, ts, used):
    """Rule 2: each constant as its value, and each negative number as one token."""
    out = []
    for i, t in enumerate(ts):
        path = P["::"] in (ts[i - 1] if i else None, ts[i + 1] if i + 1 < len(ts) else None)
        if t[0] == "id" and re.fullmatch(r"[A-Z][A-Z0-9_]+", t[1]) and not path and t[1] not in unit.tables:
            used.add((home(unit, file, t[1]), t[1]))
            t = Value(unit, file).constant(t[1])
        if t[0] == "id" and t[1] in LIMITS and out[-2:] == toks("f64::"):
            del out[-2:]
            t = ("f", LIMITS[t[1]])
        if t[0] == "f" and out and out[-1] == P["-"]:
            before = out[-2] if len(out) > 1 else P["("]
            operand = before[0] in "if" or before[0] == "id" and before not in KEYWORDS
            if not operand and before not in (P[")"], P["]"]):
                out.pop()
                t = ("f", t[1] ^ 1 << 63)
        out.append(t)
    return out


# Functions


class Function:
    def __init__(self, item, rattle):
        ts = item.ts
        if ts[:1] != [word("fn")] or ts[2] != P["("]:
            raise Differs(f"the head of `{item.name}` is not known: {show(ts[:6])}")
        j = end(ts, 2)
        self.name, self.params = item.name, []
        for part in split(ts[3 : j - 1], P[","]):
            if part:
                if len(part) < 3 or part[0][0] != "id" or part[1] != P[":"]:
                    raise Differs(f"a parameter of `{item.name}` is not known: {show(part)}")
                self.params.append((part[0], part[2:]))
        k = find(ts, (P["{"],), j)
        while rattle and of_contract(ts, k):
            k = find(ts, (P["{"],), end(ts, k))
        head = ts[j:k]
        for clause in ("requires", "ensures"):
            if word(clause) in head:
                head = head[: head.index(word(clause))]
        if end(ts, k) != len(ts):
            raise Differs(f"text after the body of `{item.name}`")
        self.result, self.body = head, ts[k + 1 : -1]


def scan(ts, rule):
    """`ts` with `rule` at each place; it gives (new tokens, place after the old ones) or None."""
    out, i = [], 0
    while i < len(ts):
        hit = rule(ts, i)
        if hit:
            out += hit[0]
            i = hit[1]
        else:
            out.append(ts[i])
            i += 1
    return out


def contains(ts, i):  # rule 3
    if ts[i] != P["("]:
        return None
    j = end(ts, i)
    parts = split(ts[i + 1 : j - 1], ("p", "..="))
    if len(parts) != 2 or not starts(ts, j, ".contains(&") or ts[j + 5 : j + 6] != [P[")"]]:
        return None
    (a, b), x, le = parts, ts[j + 4], ("p", "<=")
    if [len(a), len(b)] != [1, 1] or x[0] != "id":
        return None
    return [P["("], *a, le, x, P["&&"], x, le, *b, P[")"]], j + 6


def then(ts, i):  # rule 4
    if ts[i] != P["("] or i and ts[i - 1] not in (P[";"], P["{"], P["}"]):
        return None
    j = end(ts, i)
    if not starts(ts, j, ".then(||"):
        return None
    k = end(ts, j + 2)
    body = ts[j + 4 : k - 1]
    return toks("if") + ts[i + 1 : j - 1] + toks("{ Some(") + body + toks(") } else { None }"), k


def chains(ts, i):  # rule 5
    if ts[i] != word("if"):
        return None
    j = find(ts, (P["{"],), i)
    parts = split(ts[i + 1 : j], P["&&"])
    lets = [p[:1] == [word("let")] for p in parts]
    if len(parts) == 1 or not any(lets):
        return None
    k = end(ts, j)
    if ("p", "||") in ts[i:j] or ts[k : k + 1] == [word("else")]:
        raise Differs(f"a chain of `if let` has a form that no rule covers: {show(ts[i:j])}")
    heads = []  # Each `let` alone, and the conditions between two of them together
    for p, own in zip(parts, lets):
        if heads and not own and heads[-1][:1] != [word("let")]:
            heads[-1] += [P["&&"], *p]
        else:
            heads.append([*p])
    head = []
    for p in heads:
        head += [word("if"), *p, P["{"]]
    return head + ts[j + 1 : k - 1] + [P["}"]] * len(heads), k


def fused(ts, i):  # rule 7
    if ts[i] != word("fma") or ts[i + 1 : i + 2] != [P["("]] or i and ts[i - 1] in (P["::"], P["."]):
        return None
    j = end(ts, i + 1)
    a = split(ts[i + 2 : j - 1], P[","])
    if len(a) != 3 or len(a[0]) != 1:
        return None
    return a[0] + toks(".mul_add(") + a[1] + [P[","]] + a[2] + [P[")"]], j


def with_fma(ts):  # rule 9
    a = toks(f"#[cfg({FMA})]")
    b = toks(f"#[cfg(not({FMA}))]")
    if ts[: len(a)] != a:
        raise Differs("`two_prod_err` does not start with its branch for an FMA")
    j = end(ts, len(a))
    if ts[j : j + len(b)] != b or end(ts, j + len(b)) != len(ts):
        raise Differs("`two_prod_err` has a form that no rule covers")
    return ts[len(a) + 1 : j - 1]


def calls(ts, i):
    """The place after a name and its method calls, without a last `.to_bits()`."""
    if ts[i][0] != "id":
        return i
    i += 1
    while ts[i : i + 1] == [P["."]] and ts[i + 2 : i + 3] == [P["("]] and not starts(ts, i, ".to_bits("):
        i = end(ts, i + 2)
    return i


def wrappers(ts, i):  # rule 1
    if any(starts(ts, i, f"{name}::new(f64::from_bits(") for name in ("MaybeNan", "Real")):
        j = end(ts, i + 3)
        if end(ts, i + 7) == j - 1:
            return ts[i + 4 : j - 1], j
    if starts(ts, i, "f64::from_bits("):
        j = calls(ts, i + 4)
        if starts(ts, j, ".to_bits())"):
            return ts[i + 4 : j], j + 5
    if starts(ts, i, "return f64::from_bits(("):
        j = end(ts, i + 5)
        if starts(ts, j, ".to_bits());"):
            return [ts[i], *scan(ts[i + 6 : j - 1], wrappers)], j + 5
    if starts(ts, i, "Real::new((") and starts(ts, end(ts, i + 4), "as f64)"):  # rule 10
        j = end(ts, i + 4)
        if ts[j - 3 : j - 1] == toks("as u32"):
            return toks("f64::from") + ts[i + 4 : j], j + 3
    if starts(ts, i, "Real::new(") and ts[i + 4][0] == "id" and ts[i + 5 : i + 6] == [P[")"]]:
        return [ts[i + 4]], i + 6
    if ts[i] == word("Real") and ts[i + 1 : i + 2] != [P["::"]]:
        return [word("f64")], i + 1
    return None


def same_value(f):  # rule 1, `let z = Real::new(x);`, in the first lines
    ts = f.body
    while ts[:1] == [word("let")] and starts(ts, 2, "= Real::new(") and starts(ts, 8, ");"):
        z, x, rest = ts[1], ts[7], ts[10:]
        if z[0] != "id" or x not in [p for p, _ in f.params]:
            raise Differs(f"`{show(ts[:10])}` is not understood")
        for i, t in enumerate(rest):  # A second binding of either name can change its value.
            if t == word("let") and {z, x} & set(rest[i : find(rest, (P["="],), i)]):
                raise Differs(f"`{f.name}` binds `{z[1]}` or `{x[1]}` again")
        ts = [x if t == z else t for t in rest]
    return ts


def has_words(unit, name):
    """Whether the entries of the Rust table are lists of `u64`, not pairs of `f64`."""
    return word("u64") in one(unit, unit.table_files[0], "const", name).ts[:7]


def rows(unit, ts):  # rule 6
    out, waiting = [], []
    for line in split(ts, P[";"]):
        k = end(line, 1) if line[:2] == [word("let"), P["["]] else 0
        if k and starts(line, k, "=") and line[k + 1 : k + 2] and line[k + 1] in map(word, unit.tables):
            names = split(line[2 : k - 1], P[","])
            if len(names) not in (2, 3, 4) or any(len(n) != 1 for n in names) or end(line, k + 2) != len(line):
                raise Differs(f"a table entry is not understood: {show(line)}")
            waiting.append(line[2 : k - 1])
            entry = [*toks("at(&"), line[k + 1], P[","], *line[k + 3 : -1], P[")"]]
            if not has_words(unit, line[k + 1][1]):
                line = [*toks("let ("), *line[2 : k - 1], *toks(") ="), *entry]
            else:
                line = [*line[: k + 1], *entry, *toks(".map(f64::from_bits)")]
        elif waiting:
            names = waiting.pop(0)
            want = [*toks("let ("), *names, *toks(") = row("), *names, P[")"]]
            if line != want:
                raise Differs(f"`{show(want)}` is missing before `{show(line)}`")
            continue
        out.append(line)
    if waiting:
        raise Differs("a table entry has no `row`")
    joined = out[0]
    for line in out[1:]:
        joined = [*joined, P[";"], *line]
    return joined


def single(unit, ts, i):  # rule 11
    if ts[i] not in map(word, unit.tables) or ts[i + 1 : i + 2] != [P["["]]:
        return None
    if one(unit, unit.table_files[1], "const", ts[i][1]).ts[2:6] != toks(": &[u64"):
        return None
    j = end(ts, i + 1)
    return [*toks("at(&"), ts[i], P[","], *ts[i + 2 : j - 1], P[")"]], j


def rust_function(unit, file, name, params, used):
    f = Function(one(unit, file, "fn", name), False)
    body = with_fma(f.body) if name == "two_prod_err" else f.body
    body = values(unit, file, body, used)
    for rule in (contains, then, chains, fused):
        body = scan(body, rule)
    if len(f.params) != len(params):
        raise Differs("the number of parameters is not the same")
    names = {}
    for (mine, _), theirs in zip(f.params, params):  # rule 8
        if mine != theirs:
            if theirs in body or theirs in [p for p, _ in f.params]:
                raise Differs(f"the parameter `{mine[1]}` cannot become `{theirs[1]}`")
            names[mine] = theirs
    return [t for _, t in f.params], f.result, [names.get(t, t) for t in body]


def rattle_function(unit, file, name, used):
    f = Function(one(unit, file, "fn", name), True)
    body = scan(rows(unit, same_value(f)), functools.partial(single, unit))
    body = scan(values(unit, file, body, used), wrappers)
    types = [scan(t, wrappers) for _, t in f.params]
    return [p for p, _ in f.params], types, scan(f.result, wrappers), body


def equal(what, rust, rattle):
    for i in range(max(len(rust), len(rattle))):
        if rust[i : i + 1] != rattle[i : i + 1]:
            at = max(i - 6, 0)
            raise Differs(
                f"{what}\n    Rust:   {show(rust[at:i + 8])}\n    Rattle: {show(rattle[at:i + 8])}"
            )


# Tables


def table(unit, file, name, rattle):
    """The entries: one, two, three or four bit patterns, or, in Rust, a pair of `f64`."""
    ts = one(unit, file, "const", name).ts
    eq = find(ts, (P["="],), 0)
    amp = "&" if rattle else ""
    size = ts[eq - 2]
    forms = {f"[u64; {n}]": (n, "[" + ", ".join(["{}"] * n) + "]") for n in (2, 3, 4)}
    forms["u64"] = (1, "{}")
    if not rattle:
        forms["(f64, f64)"] = (2, "(f64::from_bits({}), f64::from_bits({}))")
    fits = [form for kind, form in forms.items() if ts[2:eq] == toks(f": {amp}[{kind}; {size[1]}]")]
    if size[0] != "i" or not fits:
        raise Differs(f"the type of {name} is not known: {show(ts[:eq])}")
    (count, text), amp = fits[0], toks(amp)
    head, ts = ts[eq + 1 : eq + 1 + len(amp)], ts[eq + 1 + len(amp) : -1]
    if head != amp or ts[:1] != [P["["]] or end(ts, 0) != len(ts):
        raise Differs(f"{name} is not a list")
    lines = split(ts[1:-1], P[","])
    if lines[-1] == []:
        lines.pop()
    out = []
    for line in lines:
        numbers = [t[1] for t in line if t[0] == "i"]
        if len(numbers) != count or line != toks(text.format(*numbers)):
            raise Differs(f"{name}, entry {len(out)}: not {count} bit patterns: {show(line)}")
        out.append(tuple(numbers))
    if len(out) != size[1]:
        raise Differs(f"{name} has {len(out)} entries and its type says {size[1]}")
    return out


# The comparison


def imports(unit, file):
    found, wanted = {}, unit.imports[file]
    for item in items(unit.text[file], False):
        if item.kind == "use":
            ts = item.ts[1:-1]
            if ts[-1] == P["}"]:
                j = find(ts, (P["{"],), 0)
                path, names = show(ts[: j - 1]), split(ts[j + 1 : -1], P[","])
            else:
                path, names = show(ts[:-2]), [ts[-1:]]
            for n in names:
                if len(n) != 1 or n[0][0] != "id":
                    if n:
                        raise Differs(f"`{file}.rs` has an import that no rule covers: {show(item.ts)}")
                    continue
                found[n[0][1]] = path.replace(" ", "")
        elif item.name in wanted or item.kind in ("macro_rules", "extern"):
            raise Differs(f"`{file}.rs` has an item that no rule covers: {item.kind} {item.name}")
    for name, path in wanted.items():
        if found.get(name) != path:
            raise Differs(f"`{file}.rs` takes `{name}` from {found.get(name)}, not from {path}")


def compare(unit):
    """Raises [`Differs`] with all differences; else gives the constants that the functions use."""
    errors, used = [], set()

    def check(what, f):
        try:
            f()
        except Differs as e:
            errors.append(f"{what}: {e}")

    def fixed(file, name, text):
        item = one(unit, file, "fn", name)
        ts = item.ts
        if file in unit.rattle:
            f = Function(item, True)
            j = end(ts, 2)
            ts = ts[:j] + f.result + [P["{"], *f.body, P["}"]]
        equal("the text must be the one in `units.py`", ts, toks(text))

    def function(file, name):
        params, types, result, body = rattle_function(unit, file, name, used)
        r_types, r_result, r_body = rust_function(unit, unit.functions[file, name], name, params, used)
        equal("the types of the parameters are not the same", sum(r_types, []), sum(types, []))
        equal("the types of the results are not the same", r_result, result)
        equal("the bodies are not the same", r_body, body)

    def lists(name):
        rust, rattle = unit.table_files
        a, b = table(unit, rust, name, False), table(unit, rattle, name, True)
        if len(a) != len(b):
            raise Differs(f"{len(a)} entries in Rust and {len(b)} in Rattle")
        for i, (x, y) in enumerate(zip(a, b)):
            if x != y:
                raise Differs(f"entry {i}: Rust {', '.join(map(hex, x))}; Rattle {', '.join(map(hex, y))}")

    def whole(file):  # Nothing in a Rattle text may be without a check.
        known = {"fn": {n for f, n in (*unit.functions, *unit.fixed) if f == file}}
        known["const"] = {n for f, n in used if f == file}
        if file in unit.table_files:
            known["const"] |= set(unit.tables)
        head = []
        for x in items(unit.text[file], True):
            if x.kind in known:
                if x.name not in known[x.kind]:
                    raise Differs(f"`{x.kind} {x.name}` is not compared with anything")
            else:
                head += x.ts
        equal("the head of the file must be the one in `units.py`", head, toks(unit.heads[file]))

    for file in unit.imports:
        check(f"the imports of {file}", lambda: imports(unit, file))
    for (file, name), text in unit.fixed.items():
        check(f"{name} ({file})", lambda: fixed(file, name, text))
    for file, name in unit.functions:
        check(f"{name} ({unit.functions[file, name]})", lambda: function(file, name))
    for name in unit.tables:
        check(name, lambda: lists(name))
    if not errors:
        for file in unit.rattle:
            check(unit.rattle[file], lambda: whole(file))
    if errors:
        raise Differs("\n".join(errors))
    return used


# The self-test

SWAP = {"+": "-", "-": "+", "*": "/", "/": "*", "<": "<=", "<=": "<", ">": ">=", ">=": ">", "&&": "||", "&": "|", ">>": "<<", "<<": ">>", "..=": ".."}


def changes(unit, used):
    """Each compared token in turn: taken out, and put in another form."""
    places = [(f, "fn", n) for (_, n), f in unit.functions.items()]
    places += [(f, "fn", n) for f, n in (*unit.functions, *unit.fixed)]
    places += [(f, "const", n) for f, n in sorted(used)]
    places += [(f, "const", n) for f in unit.table_files for n in unit.tables]
    for file, kind, name in places:
        text = unit.text[file]
        ts, at = lex(text)
        item = one(unit, file, kind, name)
        lo, hi = item.span
        skip = set()
        i = lo
        while i < hi:  # Contracts, and the branch without an FMA, are not compared.
            if file in unit.rattle and ts[i] in CONTRACT and (start := next((k for k in (i + 1, i + 2) if of_contract(ts, k)), 0)):
                j = end(list(ts), start)
                skip |= set(range(i, j))
                i = j
            elif name == "two_prod_err" and starts(list(ts[i:i + 5]), 0, "#[cfg(not"):
                j = end(list(ts), end(list(ts), i + 1))
                skip |= set(range(end(list(ts), i + 1) + 1, j - 1))
                i = j
            else:
                i += 1
        for i in range(lo, hi):
            last_comma = kind == "const" and ts[i : i + 2] == (P[","], P["]"])  # It has no effect.
            if i in skip or last_comma:
                continue
            a, b = at[i]
            kind_, value = ts[i]
            new = [""]
            if kind_ == "id":
                new.append("other")
            elif kind_ == "i":
                new.append(str(value + 1))
            elif kind_ == "f":
                new.append(repr(real(value + 1)))
            elif value in SWAP:
                new.append(SWAP[value])
            for n in new:
                line = text.count("\n", 0, a) + 1
                yield file, f"{file}:{line}: `{text[a:b]}` -> `{n}`", text[:a] + " " + n + " " + text[b:]


def refused(unit, change):
    file, what, text = change
    try:
        compare(unit.changed(file, text))
    except Differs:
        return None
    return what


def self_test(unit):
    every = changes(unit, compare(unit))
    with multiprocessing.Pool(min(8, os.cpu_count() or 1)) as pool:
        got = list(pool.imap(functools.partial(refused, unit), every, chunksize=50))
    count, kept = len(got), [what for what in got if what]
    print(f"self-test of {unit.name}: {count} changes, {count - len(kept)} refused")
    for k in kept:
        print(f"  NOT refused: {k}")
    return not kept


def main():
    ap = argparse.ArgumentParser(description="Compares functions of fmath with their proved copies in Rattle.")
    ap.add_argument("--self-test", action="store_true", help="change each compared token and look for a refusal")
    a = ap.parse_args()
    try:
        units = [u.load() for u in UNITS]
    except OSError as e:
        print(f"compare: {e}", file=sys.stderr)
        return 2
    good = True
    for u in units:
        try:
            used = compare(u)
        except Differs as e:
            print(f"{u.name}: the Rust and the Rattle text do not agree:\n{e}")
            good = False
            continue
        constants = len({n for f, n in used if f in u.rust})
        print(f"{u.name}: the texts agree: {len(u.functions)} functions, {constants} constants, {len(u.tables)} tables.")
    if not good:
        return 1
    print("Not proved:")
    for n in (*(n for u in units for n in u.not_proved), *NOT_PROVED):
        print(f"  - {n}")
    return 0 if not a.self_test or all([self_test(u) for u in units]) else 1


if __name__ == "__main__":
    sys.exit(main())
