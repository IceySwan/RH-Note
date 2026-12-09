# Repository instructions

These instructions apply to the active Typst edition.

## Scope

- Before editing Typst, read `notation.md`, `TYPST-STYLE.md`, and the existing `styles/operator.typ` and `styles/lib.typ`.
- The Typst entry is `RH.typ`; the active sources include the preface, Chapters 1–5, Appendix A (`contents/App-1-spectral-waveform.typ`), and the figures actually imported by the entry or those chapters. Inspect actual imports and nested instructions before editing.
- Read `docs/label-final-report.md` for the established label conventions and `docs/BOOK-REVIEW.md` for historical review context. Do not treat historical review prompts as authorization for a fresh mathematical rewrite. Preserve the existing mathematical exposition, chapter structure, equation labels, references, figures, and language. Formatting work does not authorize mathematical repairs, proof expansion, or translation.
- The repository also archives the legacy LaTeX sources under `latex/`. This policy governs the active Typst sources. Do not change the canonical source relationship, archived `latex/` files, or conversion pipeline without explicit authorization. If Typst is regenerated from LaTeX, adapt the generator in a separately approved task so changes survive regeneration.

## Mandatory mathematical source conventions

- Write every display equation as a block: opening `$` alone; body indented two spaces relative to the surrounding text; closing `$` alone, with an optional equation label on the same line.
- Put spaces around binary operators and relations, after commas/semicolons in function arguments and matrices, and between independent factors. Keep unary signs attached to their operands. Parenthesize all explicit subscripts and superscripts; subscript before superscript.
- Use the shared operators in `/styles/operator.typ` via `/styles/lib.typ`. Preserve RH-specific notation: `A^(ast)` for entrywise conjugation, `A^(T)` for transpose, `A^(dagger)` for Hermitian transpose, and `overline(...)` for explicitly defined barred spectral data. Never substitute bars for stars or infer pairing of the two discrete spectra.
- Do not globally replace mathematical tokens in prose, raw code, comments, labels, or unrelated mathematical contexts. Follow the detailed examples and exceptions in the two policy files.

## Editing and verification

- For a migration, pin the starting HEAD, inspect the worktree and actual Typst version, inventory operator uses and labels, and compile a baseline from the repository root. Preserve pre-existing changes.
- Make small, reviewable commits: shared operator implementation and its consumers; source-format changes; documentation/verification records. Do not auto-merge or push without authorization.
- Run `typst compile --root . RH.typ .build/RH.pdf` (create `.build/` first). Compare with the baseline: compilation warnings, labels/references, outline, representative PDF formulas, matrix alignment, spectral labels and long equations. Run the math linter if it is installed and adapted to RH. The algebraic-volume star restriction N001 must never apply here. Preserve the existing STIX Two Math configuration and the shared operator interface; do not copy an entire algebra-note style library. Do not claim that a check ran if it did not.
- Report mathematical issues encountered separately with location and evidence; do not silently change equations during a formatting-only task. A narrowly authorized correction to the preface notation statement may be recorded in its own commit; other mathematical corrections remain outside a formatting pass. If a baseline failure prevents complete verification, record it and avoid introducing new failures.
