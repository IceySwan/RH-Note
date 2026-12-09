// ============================================================
// Theorem & Proof Environments (Self-Contained, Zero External Packages)
// - Bilingual (zh / en) labels following `text.lang`
// - Hairline-bordered tinted theorem box + borderless `remark`
// - Shared 3-level numbering (Chapter.Section.Number) for theorems & corollaries
// - Environment typography: upright WenKai for zh; AMS italic/upright split for en
// - Stateless AST tail dispatcher for QED placement
// ============================================================

#import "theme.typ": body-font, environment-font, heading-font, primary-color, secondary-color

// ============================================================
// 1. State & Configuration
// ============================================================

#let _theorem-counter = counter("math-note-theorem")
#let _theorem-numbering = state("math-note-theorem-numbering", "1.1")
#let _qed-symbol-state = state("math-note-qed-symbol", sym.square)

#let set-theorem-numbering(pattern) = _theorem-numbering.update(pattern)
#let set-qed-symbol(symbol) = _qed-symbol-state.update(symbol)
#let reset-theorem-counter() = _theorem-counter.update(0)

// ============================================================
// 2. Bilingual (zh / en) Labels & Palette
// ============================================================

#let _i18n-map = (
  theorem: (zh: "定理", en: "Theorem"),
  lemma: (zh: "引理", en: "Lemma"),
  corollary: (zh: "推论", en: "Corollary"),
  axiom: (zh: "公理", en: "Axiom"),
  definition: (zh: "定义", en: "Definition"),
  proposition: (zh: "命题", en: "Proposition"),
  assumption: (zh: "假设", en: "Assumption"),
  property: (zh: "性质", en: "Property"),
  conjecture: (zh: "猜想", en: "Conjecture"),
  example: (zh: "例", en: "Example"),
  exercise: (zh: "练习", en: "Exercise"),
  problem: (zh: "问题", en: "Problem"),
  remark: (zh: "注", en: "Remark"),
  proof: (zh: "证明", en: "Proof"),
  solution: (zh: "解", en: "Solution"),
)

#let _i18n(spec) = context {
  if type(spec) == dictionary { spec.at(text.lang, default: spec.at("en", default: "")) } else { spec }
}

// Base accent hue per environment (`none` = borderless `remark`).
#let _env-accents = (
  theorem: red.darken(15%),
  lemma: teal.darken(20%),
  corollary: primary-color,
  axiom: green.darken(25%),
  definition: olive.darken(20%),
  proposition: secondary-color,
  assumption: purple.darken(20%),
  property: eastern.darken(20%),
  conjecture: navy,
  example: green.darken(20%),
  exercise: orange.darken(15%),
  problem: eastern.darken(15%),
  remark: none,
)

#let _upright-envs = ("definition", "example", "exercise", "problem", "remark")
#let _cjk-regex = regex("[\p{Han}\p{Hiragana}\p{Katakana}\u{3000}-\u{303F}\u{FF00}-\u{FFEF}]")

// ============================================================
// 3. Typography & Unified Renderer
// ============================================================

#let _has-content(val) = (
  (type(val) == str and val != "") or (type(val) == content and val != [] and val != [#""])
)

#let _style-env-body(italic-en, body) = context {
  if text.lang == "zh" {
    set text(font: environment-font, style: "normal")
    show strong: set text(font: body-font)
    show emph: it => {
      set text(font: body-font, style: "italic")
      show _cjk-regex: set text(style: "normal")
      it.body
    }
    body
  } else {
    set text(style: if italic-en { "italic" } else { "normal" })
    body
  }
}

#let _render(accent, heading-title, breakable: true, body) = {
  let styled = if accent == none {
    (inset: (y: 0.25em),)
  } else {
    (
      inset: (x: 1.1em, y: 0.9em),
      fill: accent.lighten(95%),
      stroke: 0.5pt + accent.lighten(35%),
      radius: .35em,
    )
  }
  block(
    width: 100%,
    breakable: breakable,
    ..styled,
    context {
      set par(first-line-indent: (amount: par.first-line-indent.amount, all: false))
      if _has-content(heading-title) {
        text(font: heading-font, weight: "semibold")[#heading-title.]
        h(0.5em)
      }
      body
    },
  )
}

// ============================================================
// 4. Shared 3-Level Numbering & Environment Factory
// ============================================================

#let _heading-prefix(loc, levels: 2) = {
  let h = counter(heading).at(loc)
  let prefix = h.slice(0, calc.min(h.len(), levels))
  if prefix.at(0, default: none) == 0 { prefix.slice(1) } else { prefix }
}

#let _format-number(loc, offset: 0) = {
  numbering(_theorem-numbering.at(loc), .._heading-prefix(loc), _theorem-counter.at(loc).first() + offset)
}

// Sentinel closure: `show ref` recognises auto-numbered figures by identity.
#let _auto-num = (..) => none

#let _make-env(id, numbered: true) = {
  let accent = _env-accents.at(id)
  let italic-en = id not in _upright-envs

  (title: "", number: auto, supplement: auto, breakable: true, ..args, body) => {
    let actual-title = if args.pos().len() > 0 and title == "" { args.pos().first() } else { title }
    let sup = if supplement == auto { _i18n(_i18n-map.at(id)) } else { supplement }
    let has-num = numbered and number != none
    let custom-num = if type(number) == int { str(number) } else { number }
    let fig-numbering = if not has-num { none } else if number == auto { _auto-num } else { (..) => custom-num }

    figure(
      kind: id,
      supplement: sup,
      caption: if _has-content(actual-title) { actual-title } else { none },
      outlined: numbered,
      numbering: fig-numbering,
      {
        if has-num and number == auto { _theorem-counter.step() }
        context {
          let num-text = if not has-num { none } else if number == auto { _format-number(here()) } else { custom-num }
          let prefix = if num-text == none { sup } else { [#sup #num-text] }
          let heading-title = if _has-content(actual-title) { [#prefix (#actual-title)] } else { prefix }
          _render(accent, heading-title, breakable: breakable, _style-env-body(italic-en, body))
        }
      },
    )
  }
}

#let theorem = _make-env("theorem")
#let lemma = _make-env("lemma")
#let corollary = _make-env("corollary")
#let axiom = _make-env("axiom")
#let definition = _make-env("definition")
#let proposition = _make-env("proposition")
#let assumption = _make-env("assumption")
#let property = _make-env("property")
#let conjecture = _make-env("conjecture")
#let example = _make-env("example")
#let exercise = _make-env("exercise")
#let problem = _make-env("problem")
#let remark = _make-env("remark", numbered: false)

// ============================================================
// 5. Proof, Solution & Stateless QED Tail Dispatcher
// ============================================================

#let _qed-inline(qed-symbol) = {
  h(1fr)
  box()
  h(1fr)
  sym.wj
  box(math.equation(qed-symbol, block: false))
  linebreak()
}

#let _attach-qed(body, qed-symbol) = {
  let items = if body.has("children") { body.children } else { (body,) }
  while items.len() > 0 and (items.last() == [ ] or items.last() == [] or items.last().func() == parbreak) {
    items = items.slice(0, -1)
  }
  if items.len() == 0 { return _qed-inline(qed-symbol) }

  let prefix = if items.len() > 1 { items.slice(0, -1).join() } else { none }
  let last = items.last()

  if last.func() == list.item {
    prefix
    list.item(_attach-qed(last.body, qed-symbol))
  } else if last.func() == enum.item {
    prefix
    enum.item(last.at("number", default: auto), _attach-qed(last.body, qed-symbol))
  } else if last.func() == terms.item {
    prefix
    terms.item(last.term, _attach-qed(last.description, qed-symbol))
  } else if last.func() == math.equation and last.block and not last.has("label") and not last.has("numbering") {
    prefix
    {
      set math.equation(numbering: (..) => box(math.equation(qed-symbol, block: false)), number-align: end + bottom)
      last
      counter(math.equation).update(i => calc.max(0, i - 1))
    }
  } else {
    prefix
    last
    _qed-inline(qed-symbol)
  }
}

#let proof(title: auto, qed: auto, ..args, body) = context {
  let actual-title = if args.pos().len() > 0 and title == auto {
    args.pos().first()
  } else if title == auto {
    _i18n-map.at("proof")
  } else {
    title
  }
  let qed-symbol = if qed == auto { _qed-symbol-state.get() } else { qed }

  block(
    width: 100%,
    inset: (y: .3em),
    {
      set text(style: "normal")
      set par(first-line-indent: (amount: par.first-line-indent.amount, all: false))
      emph(_i18n(actual-title))
      [.]
      sym.space
      if qed-symbol != none { _attach-qed(body, qed-symbol) } else { body }
    },
  )
}

#let solution(title: auto, qed: none, ..args, body) = proof(
  title: if title == auto and args.pos().len() == 0 { _i18n-map.at("solution") } else { title },
  qed: qed,
  ..args,
  body,
)

// ============================================================
// 6. Unified Show Rule
// ============================================================

#let show-theorems(body) = {
  show figure: it => {
    if type(it.kind) == str and it.kind in _env-accents {
      set align(start)
      it.body
    } else {
      it
    }
  }

  show ref: it => {
    if it.form == "page" { return it }
    let el = it.element
    if el != none and el.func() == figure and type(el.kind) == str and el.kind in _env-accents {
      let title = if el.caption != none { el.caption.body } else { none }
      let sup = if it.supplement == auto { el.supplement } else { it.supplement }
      let loc = el.location()
      let display-num = if el.numbering == _auto-num {
        context _format-number(loc, offset: 1)
      } else if el.numbering != none {
        (el.numbering)()
      } else {
        none
      }
      link(loc, {
        if display-num == none {
          if _has-content(sup) { sup }
          if _has-content(title) [ (#title)]
        } else {
          if _has-content(sup) {
            sup
            " "
          }
          display-num
        }
      })
    } else {
      it
    }
  }

  body
}
