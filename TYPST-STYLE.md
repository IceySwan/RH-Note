# Typst Mathematical Source Style

Applies to the active Typst sources of RH Notes, including Appendix A and imported figures. Mathematical meanings are governed by `notation.md`; existing LaTeX rules remain separate.

## 1. Inline and display equations

Inline equations have no padding inside the dollar delimiters: `$A + B = C$`.

Every display equation uses block form. Both dollar delimiters are on their own lines at the surrounding text's indentation; indent the body two additional spaces. Place an existing label after the closing delimiter on the same line. No blank lines are required around the equation. The punctuation belongs to the sentence; when the displayed equation ends the sentence, put the punctuation inside the formula. Preserve the intended punctuation and labels during migration.

```typst
由 Lax 对可得
$
  J_(x) + rm(i) z [sigma_(3), J] = P J.
$ <ch2-eq-example>
```

Inside a theorem or proof:

```typst
#proof[
  由已知关系可得
  $
    A + B = C.
  $
]
```

Do not write `$ A + B = C $` as a one-line display or attach the formula to either delimiter. Keep a multiline derivation in one display when it is one logical equation; do not split an existing numbered equation merely for source formatting.

## 2. Operators, relations and factors

Use one source space on both sides of binary operators and relations, including within attachments and function arguments. A newline with indentation also separates tokens. Keep unary plus/minus attached to the operand. Separate independent factors by one space; keep function names and their arguments adjacent. Use spaces after commas and semicolons, not before them. Do not insert discretionary math spacing solely to imitate source whitespace.

| Avoid | Prefer |
| --- | --- |
| `A+B=C` | `A + B = C` |
| `x>=0` | `x >= 0` |
| `rm(i)k` | `rm(i) k` |
| `- 2k` | `-2 k` |
| `A B-C A` | `A B - C A` |
| `q(x,t)` | `q(x, t)` |
| `mat(a,b;c,d)` | `mat(a, b; c, d)` |
| `sum_(n=0)^infinity` | `sum_(n = 0)^(infinity)` |
| `A^(T)B` | `A^(T) B` |

Do not infer multiplication from concatenated multi-letter identifiers. Keep defined identifiers such as `specvar`, `density`, `sin`, `exp`, `ker`, `Re`, `Im` intact. Use `dot` or `times` when an explicit multiplication sign is mathematically needed. Never treat a superscript `ast` as multiplication.

## 3. Attachments and accents

Always parenthesize explicit subscripts and superscripts, including single-token arguments. If both occur, place the subscript first. Do not insert a space between the base and its attachment. Separate matrix row and column indices (`A_(1 1)` for entry (1,1)); `A_(11)` is the single index eleven. Preserve actual integer indices and compound multi-indices. Do not change index meaning.

```typst
q_(x), q_(x x), A_(i j), A_(1 1), J_(pm)^(dagger)
specvar_(k)^(ast), overline(specvar)_(j)^(ast)
hat(sigma)_(3), J^((1)), rm(e)^(-rm(i) theta)
```

Apply accents to the intended base, not to its attachments, unless the mathematical operation genuinely covers the whole expression. Do not turn a coefficient index into an exponent or change the nesting of conjugation, inverse, transpose, derivative and evaluation. Preserve a genuinely ordered composite of operations with explicit grouping when needed.

## 4. Fractions, delimiters and standard symbols

Use `abs(...)`, `norm(...)` and `det(...)` for their distinct meanings. Preserve the meaning of conditional bars, evaluation bars, bra-ket delimiters and contour integrals. Use `a \/ b` for simple slash-style inline quotients when needed, and grouped fractions `(a + b) / (c + d)` for stacked fractions. Do not change fraction scope. Avoid stacked fractions in running text when a slash is clear. Use ordinary function parentheses and native sizing; use `lr(...)` only when explicit sizing is needed. Keep intentional whitespace/spacing controls in matrices, aligned equations and special constructs.

Prefer Typst names over literal Unicode mathematical symbols where the installed version provides a matching symbol: `!=`, `<=`, `>=`, `->`, `==>`, `<==>`, `in.not`, `subset.eq`, `inter`, `union`, `without`, `plus.minus`. Use `==>` (corresponding to LaTeX `\implies`) for logical implication and `<==>` for logical equivalence instead of `=>` / `<=>`. Existing RH `pm`/`mp` helpers are permitted; prefer `J_(pm)` to literal `J_±` when it denotes the same pair. Preserve native `plus.minus` where intentional. Use the native `integral` and its contour variants (`integral.cont`); do not abbreviate them to `int`, and keep `integral` in label names. Do not mechanically change integral bounds or orientation. Do not rewrite quoted strings, prose, or code examples. Preserve the meaning of arrows (e.g. `==>` versus `=>` for maps/arrows where distinct) rather than mechanically replacing them by shorter tokens. The named sets `RR`, `CC` and existing aliases may be retained; no glyph-only migration is needed.

## 5. Alignment and matrices

Use `&` at a consistent relation column and `\` as the math row separator; use two-space indentation for the display body. Matrix entries use commas, rows use semicolons. Keep all rows/columns, omitted entries, delimiters and alignment semantics intact.

```typst
$
  J_(x) & = psi_(x) E + psi E_(x) \
        & = P J - rm(i) z [sigma_(3), J].
$
$
  P = mat(0, q; -q^(ast), 0).
$
```

In a formatting migration, preserve an existing matrix's blank cells rather than guessing they are zero. Use meaningful line breaks for long formulas; do not alter equation count, references, or signs to make a line shorter.

## 6. Verification and migration

Follow this file and `notation.md` for all new and edited Typst sources. The `RH-STYLE-01` formatting pass (migrating the 293 baseline single-line displays, `prod`, `sech`, explicit attachments, `==>`/`<==>`, and label cleanup; see `docs/RH-STYLE-01_REPORT.md`) has been completed—preserve those conventions. `docs/label-final-report.md` records earlier label work; recompute the current label/reference inventory rather than using its historical counts as a gate. New labels follow the existing chapter/appendix convention only when needed; no label migration is part of this task. Keep any future operator library changes separate from large formatting diffs. Use a parser-aware transformation or careful token-aware edits (`scripts/format_math.py` is available for formatting and attachment checks); regex is suitable for finding candidates, not blindly rewriting all dollar-delimited spans, underscores, stars or backslashes. Exclude raw blocks, comments, strings, code-mode `$` expressions where appropriate, and unrelated `latex/` sources.

For mechanical edits verify unchanged mathematical token sequences modulo the explicitly authorized syntax/alias changes, balanced delimiters, stable labels and references, and valid Typst output. Compile from the root with `typst compile --root . RH.typ .build/RH.pdf`; compare a baseline and inspect representative PDF pages. Preserve mathematical errors as separately reported review items unless correction is authorized.

Optional enforcement: port `scripts/lint_math.py` and relevant tests from algebra-note, but adapt its path scopes, warning/error levels, and rules to RH. N001 (superscript-star prohibition in algebraic volumes) must NOT apply to RH. Keep legitimate `ast`, inverse, derivative, `pm`/`mp`, `rm`, `specvar`, Dirac notation and evaluation bars valid. W105 prefers `prod`. Add a parser-aware display-block check (including labeled closing `$`, nesting in proofs, inline math and raw code) because the source linter at the referenced algebra-note baseline does not currently enforce that format. In proof and figure code, determine inline versus display from syntax, not merely from a dollar-delimiter regex; preserve the intended equation mode. Do not auto-fix unresolved expressions. Verify on positive and negative fixtures before enforcing on all existing files. Start with changed lines and report legacy issues; switch to whole active-tree enforcement after migration. A Markdown policy guides editing; a checker enforces it.
