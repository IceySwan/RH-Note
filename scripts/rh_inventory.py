#!/usr/bin/env python3
"""Read-only inventory of the active RH Typst edition.

Collects, from the compiled document (via ``typst eval``) and from the active
sources, the data needed to compare a formatting migration with its baseline:

* every math equation (block flag, label, page, body content tree);
* every label definition and ``@ref`` in the active sources;
* resolved reference targets and headings (outline);
* page count.

Usage (from the repository root)::

    python scripts/rh_inventory.py --out .build/inventory.json
    python scripts/rh_inventory.py --compare .build/base.json .build/new.json

The comparison normalises the equation bodies by removing source-whitespace
``space`` nodes (Typst math ignores them outside text runs) so that a pure
source-format change must yield identical trees.  Nothing in the repository is
modified.
"""
from __future__ import annotations

import argparse
from collections import Counter
import json
import re
import subprocess
import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parent.parent

EQ_EXPR = (
    "query(math.equation).map(it => ("
    "block: it.block, "
    "label: if it.has(\"label\") { str(it.label) } else { none }, "
    "page: it.location().page(), "
    "body: it.body))"
)
REF_EXPR = "query(ref).map(r => str(r.target))"
HEAD_EXPR = (
    "query(heading).map(h => (level: h.level, "
    "label: if h.has(\"label\") { str(h.label) } else { none }, "
    "page: h.location().page(), body: h.body))"
)

LABEL_DEF = re.compile(r"(?<![\w\\(])<([A-Za-z][\w:.\-]*)>")
LABEL_REF = re.compile(r"(?<![\w\\/@])@([A-Za-z][\w:.\-]*[\w])")


def typst_eval(expr: str) -> object:
    proc = subprocess.run(
        ["typst", "eval", "--root", ".", "--in", "RH.typ", expr],
        cwd=ROOT, capture_output=True, text=True, encoding="utf-8",
    )
    if proc.returncode != 0:
        sys.stderr.write(proc.stderr)
        raise SystemExit(f"typst eval failed: {expr[:60]}")
    return json.loads(proc.stdout)


def active_sources() -> list[Path]:
    """Follow #include / #import of local files starting at RH.typ."""
    seen: list[Path] = []
    stack = [ROOT / "RH.typ"]
    pat = re.compile(r"^\s*(?://\s*)?#(?:include|import)\s+\"([^\"]+\.typ)\"", re.M)
    while stack:
        p = stack.pop()
        if p in seen or not p.exists():
            continue
        seen.append(p)
        for m in pat.finditer(p.read_text(encoding="utf-8")):
            line_start = p.read_text(encoding="utf-8").rfind("\n", 0, m.start()) + 1
            line = p.read_text(encoding="utf-8")[line_start:m.end()]
            if line.lstrip().startswith("//"):
                continue  # commented import is not active
            target = m.group(1)
            q = ROOT / target.lstrip("/") if target.startswith("/") else p.parent / target
            stack.append(q.resolve())
    return sorted(seen)


def strip_comments(text: str) -> str:
    text = re.sub(r"/\*.*?\*/", "", text, flags=re.S)
    return re.sub(r"(?<!:)//[^\n]*", "", text)


def source_labels() -> dict:
    defs: dict[str, list[str]] = {}
    refs: dict[str, int] = {}
    for p in active_sources():
        rel = p.relative_to(ROOT).as_posix()
        if rel.startswith("styles/"):
            continue
        text = strip_comments(p.read_text(encoding="utf-8"))
        text = re.sub(r"`[^`\n]*`", "", text)
        for m in LABEL_DEF.finditer(text):
            line = text.count("\n", 0, m.start()) + 1
            defs.setdefault(m.group(1), []).append(f"{rel}:{line}")
        for m in LABEL_REF.finditer(text):
            refs[m.group(1)] = refs.get(m.group(1), 0) + 1
    return {"defs": defs, "refs": refs}


ALIAS_MACRON = False  # set by --alias-macron: treat accent(x, macron) as overline(x)


def strip_space(node):
    if isinstance(node, dict):
        if ALIAS_MACRON and node.get("func") == "accent" and node.get("accent") == "̄":
            return {"func": "overline", "body": strip_space(node["base"])}
        if node.get("func") == "sequence":
            kids = [strip_space(c) for c in node.get("children", []) if not (isinstance(c, dict) and c.get("func") == "space")]
            if len(kids) == 1:
                return kids[0]
            return {"func": "sequence", "children": kids}
        return {k: strip_space(v) for k, v in node.items()}
    if isinstance(node, list):
        return [strip_space(c) for c in node]
    return node


def collect(out: Path) -> None:
    eqs = typst_eval(EQ_EXPR)
    data = {
        "sources": [p.relative_to(ROOT).as_posix() for p in active_sources()],
        "equations": eqs,
        "refs_resolved": typst_eval(REF_EXPR),
        "headings": typst_eval(HEAD_EXPR),
        "labels": source_labels(),
    }
    out.parent.mkdir(parents=True, exist_ok=True)
    out.write_text(json.dumps(data, ensure_ascii=False, indent=1), encoding="utf-8")
    block = sum(1 for e in eqs if e["block"])
    labelled = sum(1 for e in eqs if e["label"])
    d = data["labels"]["defs"]
    dup = {k: v for k, v in d.items() if len(v) > 1}
    dangling = sorted(k for k in data["labels"]["refs"] if k not in d and not k.startswith(("Fan", "Ablowitz")))
    print(f"sources: {len(data['sources'])}")
    print(f"equations: {len(eqs)} (block {block}, inline {len(eqs) - block}, labelled {labelled})")
    print(f"label defs: {len(d)} (duplicates {len(dup)}); @refs: {sum(data['labels']['refs'].values())} to {len(data['labels']['refs'])} targets")
    print(f"resolved refs: {len(data['refs_resolved'])}; headings: {len(data['headings'])}")
    print(f"refs without a source label (citations or dangling): {dangling}")


def compare(a_path: Path, b_path: Path, show: int) -> int:
    a = json.loads(a_path.read_text(encoding="utf-8"))
    b = json.loads(b_path.read_text(encoding="utf-8"))
    rc = 0
    ea, eb = a["equations"], b["equations"]
    print(f"equations: {len(ea)} -> {len(eb)}")
    if len(ea) != len(eb):
        rc = 1
    nb = sum(e["block"] for e in ea), sum(e["block"] for e in eb)
    print(f"block equations: {nb[0]} -> {nb[1]}")
    # Align by content (document order can shift when floats reflow).
    def key(e):
        return json.dumps([e["block"], e["label"], strip_space(e["body"])], ensure_ascii=False, sort_keys=True)
    ka, kb = [key(e) for e in ea], [key(e) for e in eb]
    removed = Counter(ka) - Counter(kb)
    added = Counter(kb) - Counter(ka)
    moved = sum(1 for x, y in zip(ka, kb) if x != y) if not removed and not added else 0
    diffs = sum(removed.values()) + sum(added.values())
    shown = 0
    for sign, bag, src in (("-", removed, ea), ("+", added, eb)):
        for k in bag:
            if shown >= show:
                break
            idx = (ka if sign == "-" else kb).index(k)
            e = src[idx]
            print(f"  {sign} eq #{idx} p{e['page']} label {e['label']} block {e['block']}: {k[:300]}")
            shown += 1
    if moved:
        print(f"  (same multiset; {moved} positions differ only by document order, e.g. float reflow)")
    print(f"equation content/label/block differences: {diffs}")
    rc |= diffs > 0
    for key in ("refs_resolved",):
        same = a[key] == b[key]
        print(f"{key}: {len(a[key])} -> {len(b[key])} {'same' if same else 'DIFFERENT'}")
        rc |= not same
    ha = [(h["level"], h["label"], h["body"]) for h in a["headings"]]
    hb = [(h["level"], h["label"], h["body"]) for h in b["headings"]]
    print(f"headings: {len(ha)} -> {len(hb)} {'same' if ha == hb else 'DIFFERENT'}")
    rc |= ha != hb
    la, lb = a["labels"], b["labels"]
    print(f"label defs: {len(la['defs'])} -> {len(lb['defs'])}; set {'same' if set(la['defs']) == set(lb['defs']) else 'DIFFERENT'}")
    if set(la["defs"]) != set(lb["defs"]):
        print("  removed:", sorted(set(la["defs"]) - set(lb["defs"])))
        print("  added:", sorted(set(lb["defs"]) - set(la["defs"])))
        rc = 1
    print(f"@refs: {sum(la['refs'].values())} -> {sum(lb['refs'].values())}; {'same' if la['refs'] == lb['refs'] else 'DIFFERENT'}")
    rc |= la["refs"] != lb["refs"]
    pa = max((e["page"] for e in ea), default=0)
    pb = max((e["page"] for e in eb), default=0)
    print(f"last equation page: {pa} -> {pb}")
    return int(rc)


def main() -> None:
    ap = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    ap.add_argument("--out", type=Path)
    ap.add_argument("--compare", nargs=2, type=Path)
    ap.add_argument("--show", type=int, default=20)
    ap.add_argument("--alias-macron", action="store_true",
                    help="normalise macron accents to overline (authorised spectral migration)")
    args = ap.parse_args()
    global ALIAS_MACRON
    ALIAS_MACRON = args.alias_macron
    if args.compare:
        raise SystemExit(compare(*args.compare, args.show))
    collect(args.out or ROOT / ".build" / "inventory.json")


if __name__ == "__main__":
    main()
