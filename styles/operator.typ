// ============================================================
// Mathematical Operators & Symbols Library
// Fully decoupled from document layout and visual theme
// ============================================================

#import "@preview/xarrow:0.3.1": xarrow

// 1. Circled Operations (Native Symbols)
#let oplus = sym.plus.o
#let otimes = sym.times.o

// 2. Mathematical Glyph Shorthands & Delimiters
#let prod = sym.product
#let langle = sym.chevron.l
#let rangle = sym.chevron.r

// 3. Named Algebraic Operators (math.op)
#let ker = math.op("ker")
#let Im = math.op("Im")
#let sech = math.op("sech")
// Compatibility alias only: active sources write the native `integral`.
#let int = sym.integral
// 4. Linear Algebra & Matrix Operators
#let tr = math.op("tr")
#let det = math.op("det")
#let rank = math.op("rank")
#let diag = math.op("diag")
#let sgn = math.op("sgn")
#let adj = math.op("adj")
#let span = math.op("span")

// 5. Dots Shorthands
#let vdots = sym.dots.v
#let ddots = sym.dots.down

// Riemann-Hilbert notation.
#let rm = math.upright
#let pv = math.op("p.v.")
#let specvar = sym.zeta
#let density = sym.nu
#let bra(x) = $lr(chevron.l #x bar.v)$
#let ket(y) = $lr(bar.v #y chevron.r)$
#let pairing(x, y) = $lr(chevron.l #x bar.v #y chevron.r)$
#let Re = math.op("Re")
#let Res = math.op("Res")
#let pm = sym.plus.minus
#let mp = sym.minus.plus
