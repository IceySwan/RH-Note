# Mathematical Notation — RH Notes

Adapted from `IceySwan/algebra-note` at `23c43572a2ebcdc4b39ec178ef2638f4c463f598`. This governs Typst mathematical notation in the active RH Notes sources (the baseline `RH-STYLE-01` migration recorded in `docs/RH-STYLE-01_REPORT.md` has been applied).

## 1. Core notation

| Concept | Typst source | Meaning |
| --- | --- | --- |
| Complex conjugation | `z^(ast)`, `A^(ast)` | Scalar or entrywise conjugation |
| Transpose | `A^(T)` | Ordinary transpose |
| Hermitian transpose | `A^(dagger)` | `(A^(ast))^(T)` |
| Inner-product adjoint | `T^(dagger)` | With respect to the declared inner product |
| Algebraic dual and dual map | `X^(or)`, `T^(or)` | Linear duality |
| Continuous dual and dual map | `X'`, `T'` | Continuous linear duality, where explicitly defined |
| Inverse | `A^(-1)` | Where defined |
| Commutator | `[A, B]` | `A B - B A` |
| Absolute value / norm | `abs(z)`, `norm(f)` | Distinct from determinant |
| Determinant | `det(A)` | Square matrix determinant |

Retain local prime notation for derivatives or separately named functions when already defined in the active Typst text; the historical LaTeX convention is not a license to rename those objects; do not turn primes into dual maps automatically. Prefer subscript partial derivatives in RH formulas, such as `q_(x)`, `q_(x x)`, `q_(x t)`. Conjugation on abstract spaces requires a specified conjugation or coordinates. Do not change any chapter's inner-product linearity convention during formatting.

## 2. Spectral data and reductions

Use the star for complex conjugation and an overline for explicitly designated barred spectral data. In a zero-boundary problem with two half-plane spectra, write for example:

```typst
$
  specvar_(k) in CC_(+), quad overline(specvar)_(j) in CC_(-).
$
```

The existing `specvar` alias denotes `zeta`. `overline(specvar)_(j)` labels a lower-half-plane spectral point; it is not an operation of conjugation. `specvar_(k)^(ast)` is the complex conjugate of the upper-half-plane point. `overline(specvar)_(j)^(ast)` is the conjugate of the barred point. Equality, sign, pairing and cardinalities follow only from the particular reduction and hypotheses.

The same distinction applies to barred eigenvectors, kernel vectors, their components, initial values and phase functions. In Chapters 1–4, `specvar` is the usual spectral variable. Chapter 5 keeps `k`, `lambda`, and `z = k + lambda` with its own sheet and region conventions. A typical right/left kernel pair may be written `P^(+)(specvar_(k)) v_(k) = 0` and `overline(v)_(j) P^(-)(overline(specvar)_(j)) = 0`; retain actual dimensions and orientation from the spectral problem. Do not infer that a barred row equals a Hermitian transpose.

The old text uses `macron(...)` for many of these labels. During an explicitly authorized notation migration, replace only confirmed barred spectral data by `overline(...)`, including the corresponding preface and definitions. Do not blindly replace all macrons, hats or conjugations. Audit the preface, Chapters 2–4, Appendix A and `figure/ch3-reduction-pairing.typ` together. Keep local NLS relations such as `overline(w)_(j) := w_(j)^(dagger)` only where established; do not generalize them to nonlocal reductions. Confirm the scope of closure bars and accents separately. For nonzero boundary conditions, define the actual analytic regions (which need not be upper/lower half-planes); barred data and hats follow that problem's stated symmetries. Retain conventional overlines for closures and quotient classes when defined and unambiguous.

## 3. Shared operators

The existing `styles/operator.typ` is the implementation; `styles/lib.typ` re-exports it. Prefer shared upright named operators:

| Concept | Typst source |
| --- | --- |
| Kernel, image, cokernel | `ker`, `im`, `coker` |
| Real and imaginary parts | `Re(z)`, `Im(z)` |
| Trace, determinant, diagonal, rank | `tr(A)`, `det(A)`, `diag(a, b)`, `rank(A)` |
| Residue | `Res_(z = z_(0))(f(z))` |
| Principal value | `pv` (retain existing helper) |
| Product | `prod_(k = 1)^(N) a_(k)` |
| Constants and differential | `rm(i)`, `rm(e)`, `rm(d) x` |
| Ordinary / contour integral | `integral_(a)^(b) f(x) rm(d) x`, `integral.cont_(gamma) f(z) rm(d) z` |
| Hyperbolic secant | `sech(x)` after a shared definition or native binding has been verified |
| Inner product | `langle x, y rangle` or `ip(x, y)` if a shared helper is actually needed and defined |
| Dirac notation | `bra(x)`, `ket(y)`, `pairing(x, y)` |

Keep `Im` reserved for the imaginary part; use `im` for image. Preserve upright `Re` and `Im`. The Dirac helpers are typographic: a bra's relationship to a ket is determined by the local mathematical definition, not by the helper. In particular an independent left kernel vector need not be the adjoint of a right kernel vector. Do not use a pairing helper to silently introduce a conjugation.

Preserve existing RH helpers (`rm`, `pv`, `specvar`, `density`, `bra`, `ket`, `pairing`, `pm`, `mp`) and the defined operators (`Res`, `Re`, `Im`, `ker`, `tr`, `det`, `diag`, `sech`, `prod`, `rm`, etc.) in `styles/operator.typ`; there is no need to re-import the algebraic operator catalogue. `im`, `coker`, and `ip` are not currently exported; add them only if needed. Write integrals with the native Typst names `integral` and its variants such as `integral.cont` (in formulas and in label names); the `int = sym.integral` binding is kept only for interface compatibility and is not used by the active sources. In particular do not confuse a contour integral with an ordinary integral. Prefer `prod` over `product` for new formulas, and use the shared `sech` binding instead of `op("sech")`. Use `op("...")` for occasional names. Unused algebra-note exports (`ol`, `cof`, `bigotimes`, etc.) have been retired from `styles/operator.typ`; audit remaining exports across all active and retained Typst files, figures, styles, and any generator before retiring further symbols. Do not wholesale overwrite the RH operator library with the algebra-note version.

In the preface, entrywise conjugation and Hermitian transpose follow the identity `A^(dagger) = (A^(ast))^(T)` (real entries alone do not imply `A^(ast) = A^(dagger)`; for a square matrix, equality holds exactly when `A = A^(T)`). A bra or row vector need not be a Hermitian adjoint merely because its name is barred.

## 4. Precedence and cross-volume adaptation

RH-specific notation in this file takes precedence over algebra-note's LA/AA/CA conjugation convention. Shared operator typography and source-format conventions are reusable across repositories. Quote source-specific notation faithfully when necessary and identify local exceptions. Mathematical changes and changes to the linear argument of an inner product require separate authorization.
