#!/usr/bin/env python3
"""Token-aware source formatter for Typst math in the RH notes.

Migration helper for TYPST-STYLE.md.  It never rewrites text by a global regex:
the file is scanned with a small Typst lexer (markup / code / math modes,
comments, raw blocks, strings and escapes), and only the bodies of ``$...$``
spans are re-tokenised and re-emitted.

Transformations (all intended to leave the rendered output unchanged; check
with ``scripts/rh_inventory.py --compare`` and a page-image diff):

* display equations in markup are written in block form (``$`` alone on its
  line, body indented two spaces, closing ``$`` alone with an optional label);
  inline equations lose padding spaces;
* explicit sub/superscripts are parenthesised and ordered subscript first;
  a superscript ``*`` becomes ``ast``; literal ``±``/``∓`` become ``pm``/``mp``;
* one space around binary operators and relations, none after a unary sign,
  one after commas/semicolons, none before them, one between adjacent
  independent factors (``2k`` -> ``2 k``, ``rm(i)k`` -> ``rm(i) k``).

Attachments whose current parse differs from the apparent intent (for example
``J_k(x)``, where Typst puts ``k(x)`` in the subscript, or ``x^-1``, where only
the minus sign is raised) are left untouched and reported.  Whitespace next to
strings and embedded code is never changed.

Usage::

    python scripts/format_math.py [--write] [--report out.tsv] FILE...
"""
from __future__ import annotations

import argparse
import re
import sys
from dataclasses import dataclass, field
from pathlib import Path

# ---------------------------------------------------------------------------
# Markup / code scanner: locate math spans
# ---------------------------------------------------------------------------

STMT_KEYWORDS = {"let", "set", "show", "import", "include", "if", "for", "while", "return", "context"}


@dataclass
class Span:
    start: int  # index of opening $
    end: int    # index after closing $
    ctx: str    # "markup" or "code"


class Scanner:
    def __init__(self, s: str):
        self.s = s
        self.spans: list[Span] = []

    # -- generic helpers -------------------------------------------------
    def skip_line_comment(self, i: int) -> int:
        j = self.s.find("\n", i)
        return len(self.s) if j < 0 else j

    def skip_block_comment(self, i: int) -> int:
        depth, i = 1, i + 2
        while i < len(self.s) and depth:
            if self.s.startswith("/*", i):
                depth, i = depth + 1, i + 2
            elif self.s.startswith("*/", i):
                depth, i = depth - 1, i + 2
            else:
                i += 1
        return i

    def skip_string(self, i: int) -> int:
        i += 1
        while i < len(self.s) and self.s[i] != '"':
            i += 2 if self.s[i] == "\\" else 1
        return i + 1

    def skip_raw(self, i: int) -> int:
        n = 0
        while i + n < len(self.s) and self.s[i + n] == "`":
            n += 1
        if n == 2:
            return i + 2
        close = self.s.find("`" * n, i + n)
        return len(self.s) if close < 0 else close + n

    # -- markup ------------------------------------------------------------
    def markup(self, i: int, closer: str | None = None) -> int:
        s = self.s
        while i < len(s):
            c = s[i]
            if closer and c == closer:
                return i + 1
            if c == "[" and closer:
                i = self.markup(i + 1, "]")
            elif c == "\\":
                i += 2
            elif s.startswith("//", i) and (i == 0 or s[i - 1] != ":"):
                i = self.skip_line_comment(i)
            elif s.startswith("/*", i):
                i = self.skip_block_comment(i)
            elif c == "`":
                i = self.skip_raw(i)
            elif c == "$":
                j = self.math(i + 1)
                self.spans.append(Span(i, j, "markup"))
                i = j
            elif c == "#":
                i = self.hash_expr(i + 1)
            else:
                i += 1
        return i

    # -- code --------------------------------------------------------------
    def code_region(self, i: int, closer: str) -> int:
        s = self.s
        while i < len(s):
            c = s[i]
            if c == closer:
                return i + 1
            if c == '"':
                i = self.skip_string(i)
            elif s.startswith("//", i):
                i = self.skip_line_comment(i)
            elif s.startswith("/*", i):
                i = self.skip_block_comment(i)
            elif c == "[":
                i = self.markup(i + 1, "]")
            elif c == "(":
                i = self.code_region(i + 1, ")")
            elif c == "{":
                i = self.code_region(i + 1, "}")
            elif c == "$":
                j = self.math(i + 1)
                self.spans.append(Span(i, j, "code"))
                i = j
            else:
                i += 1
        return i

    def code_statement(self, i: int) -> int:
        """`#let ...` etc.: up to the end of line at bracket depth 0."""
        s = self.s
        while i < len(s) and s[i] != "\n":
            c = s[i]
            if c == '"':
                i = self.skip_string(i)
            elif s.startswith("//", i):
                return self.skip_line_comment(i)
            elif c == "[":
                i = self.markup(i + 1, "]")
            elif c == "(":
                i = self.code_region(i + 1, ")")
            elif c == "{":
                i = self.code_region(i + 1, "}")
            elif c == "$":
                j = self.math(i + 1)
                self.spans.append(Span(i, j, "code"))
                i = j
            else:
                i += 1
        return i

    def hash_expr(self, i: int, in_math: bool = False) -> int:
        s = self.s
        m = re.compile(r"[A-Za-z_][A-Za-z0-9_\-]*" if not in_math else r"[A-Za-z_][A-Za-z0-9_]*").match(s, i)
        if m:
            if m.group(0) in STMT_KEYWORDS and not in_math:
                return self.code_statement(m.end())
            i = m.end()
        elif i < len(s) and s[i] in "([{":
            pass
        else:
            return i
        while i < len(s):
            c = s[i]
            if c == "(":
                i = self.code_region(i + 1, ")")
            elif c == "[":
                i = self.markup(i + 1, "]")
            elif c == "{":
                i = self.code_region(i + 1, "}")
            elif c == "." and i + 1 < len(s) and (s[i + 1].isalpha() or s[i + 1] == "_"):
                m = re.compile(r"[A-Za-z_][A-Za-z0-9_\-]*").match(s, i + 1)
                i = m.end()
            else:
                break
        return i

    # -- math ----------------------------------------------------------------
    def math(self, i: int) -> int:
        s = self.s
        outer = len(self.spans)
        while i < len(s):
            c = s[i]
            if c == "$":
                del self.spans[outer:]  # nested spans are left alone
                return i + 1
            if c == "\\":
                i += 2
            elif c == '"':
                i = self.skip_string(i)
            elif s.startswith("//", i):
                i = self.skip_line_comment(i)
            elif s.startswith("/*", i):
                i = self.skip_block_comment(i)
            elif c == "#":
                i = self.hash_expr(i + 1, in_math=True)
            else:
                i += 1
        raise ValueError("unterminated math")


# ---------------------------------------------------------------------------
# Math tokeniser
# ---------------------------------------------------------------------------

SHORTHANDS = sorted(
    """-> --> ->> <- <-- <<- <-> <--> => ==> <= <== <=> <==> >= != := ::= =: |-> |=>
    >-> <-< ~> ~~> <~ <~~ << >> <<< >>> ... [| |] ||""".split(),
    key=len, reverse=True,
)
BINOPS = {"+", "-", "=", "<", ">", "/", "~", "<=", ">=", "!=", ":=", "::=", "=:", "->", "-->", "<-", "<--",
          "<->", "<-->", "=>", "==>", "<==", "<=>", "<==>", "|->", "|=>", "~>", "<~", "<<", ">>"}
OPENERS = {"(", "[", "{", ",", ";", "&", "_", "^", "\\", "[|"}
CLOSERS = {")", "]", "}", "|]"}
NAMED_OPS = {
    "in", "in.not", "approx", "equiv", "prop", "subset", "subset.eq", "supset", "supset.eq", "sim", "tilde.op",
    "eq", "lt", "gt", "le", "ge", "ne", "arrow", "arrow.r", "arrow.l", "arrow.long", "arrow.r.long", "union",
    "inter", "without", "times", "dot", "dot.op", "plus.minus", "minus.plus", "pm", "mp", "plus", "minus",
    "quad", "qquad", "wide", "thin", "med", "thick", "and", "or", "not", "forall", "exists", "mid", "divides",
    "cdot", "circle", "compose", "oplus", "otimes", "lt.eq", "gt.eq", "eq.not", "colon", "where", "if",
}
UNICODE_OPS = set("∈∉≤≥≠→←↦⇒⇔≈∼≡×·⋅±∓∪∩⊂⊆∖=<>")
# identifiers that are functions in math: an attachment like `e^abs(x)` is intended
FUNCS = {
    "rm", "upright", "abs", "norm", "sqrt", "root", "hat", "tilde", "overline", "underline", "macron", "arrow",
    "dot", "dot.double", "breve", "acute", "grave", "op", "cal", "bold", "italic", "frak", "bb", "sans", "mono",
    "frac", "binom", "mat", "vec", "cases", "lr", "floor", "ceil", "round", "exp", "log", "ln", "sin", "cos",
    "tan", "sinh", "cosh", "tanh", "sech", "det", "tr", "diag", "Re", "Im", "Res", "ker", "adj", "span", "dim",
    "lim", "sup", "inf", "max", "min", "arg", "bra", "ket", "pairing", "overbrace", "underbrace", "cancel",
    "display", "inline", "script", "sscript", "limits", "scripts", "stretch", "class", "accent", "attach",
    "primes", "text", "box", "underparen", "overparen", "underbracket", "overbracket", "pv",
}


@dataclass
class Tok:
    kind: str  # WS COMMENT STR CODE ESC LB NUM IDENT SHORT PUNCT CHAR
    text: str


TOKEN_RE = re.compile(
    r"(?P<WS>\s+)|(?P<COMMENT>//[^\n]*|/\*.*?\*/)|(?P<NUM>\d+(?:\.\d+)?)"
    r"|(?P<IDENT>[A-Za-z][A-Za-z0-9]*(?:\.[A-Za-z][A-Za-z0-9]*)*)",
    re.S,
)


def tokenize(body: str) -> list[Tok]:
    toks: list[Tok] = []
    sc = Scanner(body)
    i = 0
    while i < len(body):
        c = body[i]
        m = TOKEN_RE.match(body, i)
        if m and m.lastgroup:
            toks.append(Tok(m.lastgroup, m.group(0)))
            i = m.end()
            continue
        if c == '"':
            j = sc.skip_string(i)
            toks.append(Tok("STR", body[i:j]))
            i = j
        elif c == "#":
            j = sc.hash_expr(i + 1, in_math=True)
            toks.append(Tok("CODE", body[i:j]))
            i = j
        elif c == "\\":
            if i + 1 >= len(body) or body[i + 1].isspace():
                toks.append(Tok("LB", "\\"))
                i += 1
            else:
                toks.append(Tok("ESC", body[i:i + 2]))
                i += 2
        else:
            for sh in SHORTHANDS:
                if body.startswith(sh, i):
                    toks.append(Tok("SHORT", sh))
                    i += len(sh)
                    break
            else:
                toks.append(Tok("PUNCT" if c.isascii() else "CHAR", c))
                i += 1
    assert "".join(t.text for t in toks) == body
    return toks


def match_close(toks: list[Tok], i: int) -> int:
    """Index of the token closing the group opened at i (same kind of bracket)."""
    o = toks[i].text
    c = {"(": ")", "[": "]", "{": "}"}[o]
    depth = 0
    for j in range(i, len(toks)):
        t = toks[j]
        if t.kind == "PUNCT" and t.text == o:
            depth += 1
        elif t.kind == "PUNCT" and t.text == c:
            depth -= 1
            if depth == 0:
                return j
    raise ValueError("unbalanced group")


# ---------------------------------------------------------------------------
# Transformations on a token list
# ---------------------------------------------------------------------------


@dataclass
class Report:
    issues: list[tuple[str, str]] = field(default_factory=list)  # (kind, snippet)

    def add(self, kind: str, snippet: str) -> None:
        self.issues.append((kind, " ".join(snippet.split())))


def attachment_primary(toks: list[Tok], i: int) -> tuple[int, str | None]:
    """Return (end, issue) for the attachment primary starting at toks[i].

    Typst includes trailing primes in the primary: `k_1'` is k with subscript 1'.
    """
    end, issue = _attachment_primary(toks, i)
    while end < len(toks) and toks[end].kind == "PUNCT" and toks[end].text == "'" and end > i:
        end += 1
    return end, issue


def _attachment_primary(toks: list[Tok], i: int) -> tuple[int, str | None]:
    if i >= len(toks):
        return i, "empty"
    t = toks[i]
    if t.kind == "WS":
        return i, "space-after-attach"
    if t.kind == "PUNCT" and t.text == "(":
        return match_close(toks, i) + 1, None
    if t.kind == "IDENT":
        if i + 1 < len(toks) and toks[i + 1].kind == "PUNCT" and toks[i + 1].text == "(":
            end = match_close(toks, i + 1) + 1
            if t.text not in FUNCS:
                return end, "call-in-attachment"
            return end, None
        return i + 1, None
    if t.kind in ("NUM", "STR", "CODE", "ESC", "CHAR"):
        return i + 1, None
    if t.kind in ("PUNCT", "SHORT"):
        if t.text in ("+", "-") and i + 1 < len(toks) and toks[i + 1].kind == "NUM":
            return i + 1, "signed-attachment"
        return i + 1, None
    return i + 1, None


def wrap_attachments(toks: list[Tok], rep: Report) -> list[Tok]:
    out: list[Tok] = []
    i = 0
    n = len(toks)
    while i < n:
        t = toks[i]
        if t.kind == "PUNCT" and t.text in "_^" and out and out[-1].kind != "WS":
            # collect a run of adjacent attachments
            atts: list[tuple[str, list[Tok]]] = []
            j = i
            bad = None
            while j < n and toks[j].kind == "PUNCT" and toks[j].text in "_^":
                end, issue = attachment_primary(toks, j + 1)
                if issue:
                    bad = issue
                prim = toks[j + 1:end]
                atts.append((toks[j].text, prim))
                j = end
            if bad:
                ctx = "".join(x.text for x in out[-3:]) + "".join(x.text for x in toks[i:j + 3])
                rep.add(bad, ctx.strip())
                # leave the whole attachment run as is, but format inner groups
                for op, prim in atts:
                    out.append(Tok("PUNCT", op))
                    out.extend(format_group_inner(prim, rep))
                i = j
                continue
            ops = [a[0] for a in atts]
            if ops == ["^", "_"]:
                atts = [atts[1], atts[0]]
            for op, prim in atts:
                out.append(Tok("PUNCT", op))
                out.extend(wrap_primary(prim, rep))
            i = j
            continue
        if t.kind == "PUNCT" and t.text == "(":
            k = match_close(toks, i)
            out.append(t)
            out.extend(format_group_inner(toks[i + 1:k], rep))
            out.append(toks[k])
            i = k + 1
            continue
        if t.kind == "CHAR" and t.text in ("±", "∓"):
            out.append(Tok("IDENT", "pm" if t.text == "±" else "mp"))
            i += 1
            continue
        out.append(t)
        i += 1
    return out


def format_group_inner(inner: list[Tok], rep: Report) -> list[Tok]:
    return wrap_attachments(inner, rep)


def wrap_primary(prim: list[Tok], rep: Report) -> list[Tok]:
    if prim and prim[0].kind == "PUNCT" and prim[0].text == "(":
        inner = prim[1:-1]
        if len(inner) == 1 and inner[0].text == "*":
            return [Tok("PUNCT", "("), Tok("IDENT", "ast"), Tok("PUNCT", ")")]
        return [prim[0]] + format_group_inner(inner, rep) + [prim[-1]]
    if len(prim) == 1 and prim[0].text == "*":
        prim = [Tok("IDENT", "ast")]
    elif len(prim) == 1 and prim[0].text in ("±", "∓"):
        prim = [Tok("IDENT", "pm" if prim[0].text == "±" else "mp")]
    else:
        prim = format_group_inner(prim, rep)
    return [Tok("PUNCT", "(")] + prim + [Tok("PUNCT", ")")]


def sig(toks: list[Tok], i: int, step: int) -> int | None:
    j = i + step
    while 0 <= j < len(toks):
        if toks[j].kind not in ("WS",):
            return j
        j += step
    return None


def is_ws_gap(toks: list[Tok], a: int, b: int) -> str | None:
    """Text between token a and b (exclusive), which must be whitespace only."""
    return "".join(t.text for t in toks[a + 1:b])


def set_gap(toks: list[Tok], a: int, b: int, text: str) -> list[Tok]:
    """Replace whitespace between a and b by text unless it contains a newline."""
    gap = "".join(t.text for t in toks[a + 1:b])
    if "\n" in gap or gap == text:
        return toks
    if any(t.kind != "WS" for t in toks[a + 1:b]):
        return toks
    new = toks[:a + 1] + ([Tok("WS", text)] if text else []) + toks[b:]
    return new


def protected(t: Tok) -> bool:
    return t.kind in ("STR", "CODE", "COMMENT")


def unary_context(toks: list[Tok], p: int | None) -> bool:
    if p is None:
        return True
    t = toks[p]
    if t.kind == "LB":
        return True
    if t.text in OPENERS or t.text in BINOPS:
        return True
    if t.kind == "IDENT" and t.text in NAMED_OPS:
        return True
    if t.kind == "CHAR" and t.text in UNICODE_OPS:
        return True
    return False


def space_tokens(toks: list[Tok]) -> list[Tok]:
    i = 0
    while i < len(toks):
        t = toks[i]
        p, nx = sig(toks, i, -1), sig(toks, i, +1)
        if t.kind in ("PUNCT", "SHORT") and t.text in BINOPS:
            if nx is None or toks[nx].text in CLOSERS | {",", ";"} or (p is not None and toks[p].text in ("_", "^")):
                i += 1
                continue
            if (p is not None and protected(toks[p])) or protected(toks[nx]):
                i += 1
                continue
            if t.text in ("+", "-") and unary_context(toks, p):
                toks = set_gap(toks, i, nx, "")
            elif p is not None and toks[p].kind == "STR":
                pass
            else:
                if p is not None and toks[p].text not in ("(", "[", "{"):
                    toks = set_gap(toks, p, i, " ")
                    i = sig(toks, p, +1)
                nx = sig(toks, i, +1)
                toks = set_gap(toks, i, nx, " ")
        elif t.kind == "PUNCT" and t.text in (",", ";"):
            if p is not None and toks[p].text not in (",", ";", "(", "[") and not protected(toks[p]):
                toks = set_gap(toks, p, i, "")
                i = sig(toks, p, +1)
            nx = sig(toks, i, +1)
            if nx is not None and toks[nx].text not in CLOSERS | {",", ";"} and not protected(toks[nx]):
                toks = set_gap(toks, i, nx, " ")
        elif t.kind == "PUNCT" and t.text == "&":
            if p is not None and nx is not None and p == i - 1 and toks[p].text not in ("&", "(", "\\") \
                    and toks[p].kind != "LB" and not protected(toks[p]):
                toks = toks[:i] + [Tok("WS", " ")] + toks[i:]
                i += 1
            nx = sig(toks, i, +1)
            if nx == i + 1 and toks[nx].text not in {"&"} | CLOSERS and not protected(toks[nx]):
                toks = toks[:i + 1] + [Tok("WS", " ")] + toks[i + 1:]
        elif i + 1 < len(toks):
            u = toks[i + 1]
            factor = (
                (t.kind == "NUM" and (u.kind == "IDENT" or (u.kind == "PUNCT" and u.text == "(")))
                or (t.kind == "PUNCT" and t.text in (")", "]", "}") and u.kind in ("IDENT", "NUM"))
                # `rm(i)[sigma_(3), J]`, `f(x)[...]`: a bracket after a group is a new factor
                or (t.kind == "PUNCT" and t.text == ")" and u.kind == "PUNCT" and u.text == "[")
                # the constant `rm(i)` times a parenthesised factor (not a function argument)
                or (t.text == ")" and u.text == "(" and i >= 3
                    and [x.text for x in toks[i - 3:i]] == ["rm", "(", "i"])
            )
            if factor:
                toks = toks[:i + 1] + [Tok("WS", " ")] + toks[i + 1:]
        i += 1
    return toks


def format_body(body: str, rep: Report) -> str:
    toks = tokenize(body)
    toks = wrap_attachments(toks, rep)
    toks = space_tokens(toks)
    # literal pm/mp inserted next to identifiers/numbers need separation
    out: list[Tok] = []
    for t in toks:
        if out and out[-1].kind in ("IDENT", "NUM") and t.kind == "IDENT" and t.text in ("pm", "mp"):
            out.append(Tok("WS", " "))
        if out and out[-1].kind == "IDENT" and out[-1].text in ("pm", "mp") and t.kind in ("IDENT", "NUM"):
            out.append(Tok("WS", " "))
        out.append(t)
    return "".join(t.text for t in out)


# ---------------------------------------------------------------------------
# Equation layout
# ---------------------------------------------------------------------------

LIST_MARKER = re.compile(r"^(\s*)(?:[-+]\s|/\s[^:]*:\s|\d+\.\s)")


def line_bounds(s: str, i: int) -> tuple[int, int]:
    a = s.rfind("\n", 0, i) + 1
    b = s.find("\n", i)
    return a, (len(s) if b < 0 else b)


def content_indent(line: str) -> str:
    m = LIST_MARKER.match(line)
    lead = re.match(r"\s*", line).group(0)
    return lead + "  " if m else lead


def layout_display(s: str, sp: Span, body: str) -> tuple[str, str, str]:
    """Return (prefix, new_eq_text, suffix) replacing s[sp.start:sp.end]."""
    a, _ = line_bounds(s, sp.start)
    line = s[a:s.find("\n", a) if s.find("\n", a) >= 0 else len(s)]
    before = s[a:sp.start]
    indent = content_indent(line) if before.strip() else before
    if not before.strip() and LIST_MARKER.match(line):
        indent = content_indent(line)
    lines = body.split("\n")
    first = lines[0].strip()
    rest = [ln.rstrip() for ln in lines[1:]]
    # drop trailing empty lines
    while rest and not rest[-1].strip():
        rest.pop()
    nonempty = [ln for ln in rest if ln.strip()]
    base = min((len(ln) - len(ln.lstrip()) for ln in nonempty), default=0)
    body_lines = []
    if first:
        body_lines.append(indent + "  " + first)
    for ln in rest:
        body_lines.append(indent + "  " + ln[base:] if ln.strip() else "")
    while body_lines and not body_lines[0].strip():
        body_lines.pop(0)
    eq = "$\n" + "\n".join(body_lines) + "\n" + indent + "$"
    prefix = ""
    if before.strip():
        prefix = "\n" + indent
    return prefix, eq, indent


def is_display(body: str) -> bool:
    return bool(body) and body[0].isspace() and body[-1].isspace()


def format_file(text: str, rep: Report) -> str:
    sc = Scanner(text)
    sc.markup(0)
    spans = sorted(sc.spans, key=lambda x: x.start)
    out = []
    pos = 0
    pending_break: str | None = None  # indent to use if text follows a display on its line
    for sp in spans:
        chunk = text[pos:sp.start]
        if pending_break is not None:
            chunk = break_after(chunk, pending_break)
            pending_break = None
        out.append(chunk)
        body = text[sp.start + 1:sp.end - 1]
        new_body = format_body(body, rep)
        if is_display(body):
            if sp.ctx == "markup" and body.strip():
                prefix, eq, indent = layout_display(text, sp, new_body)
                if prefix:
                    while out and out[-1].endswith((" ", "\t")):
                        out[-1] = out[-1].rstrip(" \t")
                out.append(prefix + eq)
                pending_break = indent
            else:
                out.append("$" + new_body + "$")
        else:
            out.append("$" + new_body.strip() + "$")
        pos = sp.end
    chunk = text[pos:]
    if pending_break is not None:
        chunk = break_after(chunk, pending_break)
    out.append(chunk)
    return "".join(out)


LABEL_AFTER = re.compile(r"[ \t]*<[A-Za-z][\w:.\-]*>")


def break_after(chunk: str, indent: str) -> str:
    """Text after a display's closing $: keep a label on the line, move the rest."""
    m = LABEL_AFTER.match(chunk)
    k = m.end() if m else 0
    head = " " + chunk[:k].strip() if m else ""
    tail = chunk[k:]
    nl = tail.find("\n")
    first = tail if nl < 0 else tail[:nl]
    if first.strip() and not first.strip().startswith("//"):
        return head + "\n" + indent + tail.lstrip(" \t")
    return head + tail


def main() -> None:
    ap = argparse.ArgumentParser(description="Format Typst math source (RH notes).")
    ap.add_argument("files", nargs="+", type=Path)
    ap.add_argument("--write", action="store_true")
    ap.add_argument("--report", type=Path)
    args = ap.parse_args()
    lines = []
    for f in args.files:
        rep = Report()
        old = f.read_text(encoding="utf-8")
        new = format_file(old, rep)
        changed = old != new
        print(f"{f}: {'changed' if changed else 'unchanged'}; {len(rep.issues)} attachment(s) left for review")
        for kind, snip in rep.issues:
            lines.append(f"{f.as_posix()}\t{kind}\t{snip}")
        if args.write and changed:
            with open(f, "w", encoding="utf-8", newline="") as fh:
                fh.write(new)
    if args.report:
        args.report.write_text("\n".join(lines) + "\n", encoding="utf-8")
    elif lines:
        print("\n".join(lines))


if __name__ == "__main__":
    main()
