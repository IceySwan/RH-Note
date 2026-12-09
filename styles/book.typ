#import "theme.typ": *
#import "theorems.typ": _cjk-regex, reset-theorem-counter, set-theorem-numbering, show-theorems

#let _appendix-mode = state("math-note-appendix", false)
#let _in-bibliography = state("math-note-in-bib", false)
#let _bilingual(zh, en) = context if text.lang == "zh" { zh } else { en }

// ============================================================
// Header & Footer Helpers
// ============================================================

#let _fmt-heading-label(h) = text(size: 8.5pt, fill: luma(100), font: heading-font)[
  #if h.numbering != none {
    numbering(h.numbering, ..counter(heading).at(h.location()))
    [ ]
  }
  #h.body
]

#let note-header = context {
  let here-page = here().page()
  if query(heading.where(level: 1)).any(h => h.location().page() == here-page) { return none }

  let h1s = query(selector(heading.where(level: 1)).before(here()))
  let last-h1 = h1s.at(-1, default: none)

  let h2-on-page = query(heading.where(level: 2)).filter(h => h.location().page() == here-page)
  let last-h2 = if h2-on-page.len() > 0 {
    h2-on-page.first()
  } else if last-h1 != none {
    query(selector(heading.where(level: 2)).after(last-h1.location()).before(here())).at(-1, default: none)
  } else {
    none
  }

  let right-title = if last-h1 != none { _fmt-heading-label(last-h1) } else { none }
  let left-title = if last-h2 != none {
    _fmt-heading-label(last-h2)
  } else {
    let author = document.author.join(", ")
    let running = if author != "" and document.title != none { [#author: #document.title] } else { document.title }
    text(size: 8.5pt, fill: luma(120), font: heading-font, running)
  }

  grid(
    columns: (1fr, 1fr),
    align: (left + bottom, right + bottom),
    left-title, align(right + bottom, right-title),
  )
  v(-0.4em)
  line(length: 100%, stroke: 0.4pt + stroke-color)
}

#let note-footer(pattern) = align(center)[
  #text(size: 9pt, fill: luma(100), font: heading-font, context counter(page).display(pattern))
]

// ============================================================
// Section Environments (Frontmatter / Mainmatter / Appendix)
// ============================================================

#let _cap-numbering(pattern) = (..nums) => {
  let list = nums.pos()
  if list.len() <= 3 { numbering(pattern, ..list) }
}

#let frontmatter(body) = {
  set page(numbering: "i", header: note-header, footer: note-footer("i"))
  counter(page).update(1)
  set heading(numbering: none)
  body
}

#let mainmatter(body) = {
  set page(numbering: "1", header: note-header, footer: note-footer("1"))
  counter(page).update(1)
  set heading(numbering: _cap-numbering("1.1.1"))
  show heading.where(level: 1): set heading(supplement: _bilingual([章], [Chapter]))
  show heading.where(level: 2): set heading(supplement: _bilingual([节], [Section]))
  show heading.where(level: 3): set heading(supplement: _bilingual([小节], [Subsection]))
  counter(heading).update(0)
  _appendix-mode.update(false)
  set-theorem-numbering("1.1")
  body
}

#let appendix(body) = {
  set page(header: note-header, footer: note-footer("1"))
  set heading(numbering: _cap-numbering("A.1.1"))
  show heading: set heading(outlined: false, bookmarked: true)
  show heading.where(level: 1): set heading(outlined: true, supplement: _bilingual([附录], [Appendix]))
  show heading.where(level: 2): set heading(outlined: true, supplement: _bilingual([节], [Section]))
  show heading.where(level: 3): set heading(supplement: _bilingual([小节], [Subsection]))
  counter(heading).update(0)
  _appendix-mode.update(true)
  set-theorem-numbering("A.1.1")
  body
}

// ============================================================
// Main Template: math-note
// ============================================================

#let math-note(
  title: none,
  subtitle: none,
  author: none,
  date: none,
  version: none,
  logo: none,
  paper: "a4",
  margin: (x: 20mm, top: 24mm, bottom: 22mm),
  lang: "en",
  equation-numbering: "(1.1.1)",
  theorems: true,
  body,
) = {
  set document(
    title: if title != none { title } else { "" },
    author: if author != none { author } else { () },
    date: date,
  )
  set page(paper: paper, margin: margin, header: none, footer: none)
  set text(font: body-font, size: 10.5pt, fill: text-color, lang: lang)
  set par(leading: 0.75em, linebreaks: "optimized", first-line-indent: (amount: 1.5em, all: false), justify: true)

  show link: set text(fill: link-color)
  show ref: set text(fill: link-color)
  // Keep bibliography emphasis completely native (e.g. italic English book/journal titles).
  show bibliography: it => {
    _in-bibliography.update(true)
    it
    _in-bibliography.update(false)
  }
  // Chinese prose: CJK emphasis is upright WenKai (never synthetic italic); Latin keeps true italic.
  show emph: it => context {
    if text.lang == "zh" and not _in-bibliography.get() {
      set text(font: environment-font, style: "italic")
      show _cjk-regex: set text(style: "normal")
      it.body
    } else {
      it
    }
  }

  // Raw code styling (always upright even inside English italic theorem statements)
  show raw: set text(font: code-font, size: 9pt, style: "normal")
  show raw.where(block: false): box.with(fill: fill-color, inset: (x: 3pt, y: 0pt), outset: (y: 3pt), radius: 2pt)
  show raw.where(block: true): block.with(
    fill: fill-color,
    inset: 8pt,
    radius: 4pt,
    width: 100%,
    stroke: 0.5pt + stroke-color,
  )

  // Unified heading rules with clean vertical rhythm
  let two-level-eq = equation-numbering == "(1.1)"
  show heading: it => {
    set text(font: heading-font, fill: primary-color)
    if equation-numbering != none and it.level <= (if two-level-eq { 1 } else { 2 }) {
      counter(math.equation).update(0)
    }
    if it.level <= 2 and theorems { reset-theorem-counter() }
    if it.level == 1 {
      pagebreak(weak: true)
      v(1.8em)
      text(size: 18pt, it)
      v(1.4em)
    } else if it.level == 2 {
      v(1.2em)
      text(size: 13pt, it)
      v(0.6em)
    } else if it.level == 3 {
      v(0.9em)
      text(size: 11pt, it)
      v(0.4em)
    } else {
      v(0.6em)
      text(size: 10.5pt, it)
      v(0.3em)
    }
  }

  // Math font & Chapter(.section)-based equation numbering with appendix support
  show math.equation: set text(font: math-font)
  let appendix-eq-pattern = if type(equation-numbering) == str {
    equation-numbering.replace("1", "A", count: 1)
  } else {
    equation-numbering
  }
  let default-eq-numbering = if equation-numbering != none {
    n => {
      let pat = if _appendix-mode.get() { appendix-eq-pattern } else { equation-numbering }
      let lv = counter(heading).get()
      if two-level-eq { numbering(pat, lv.at(0, default: 0), n) } else {
        numbering(pat, lv.at(0, default: 0), lv.at(1, default: 0), n)
      }
    }
  } else {
    none
  }
  set math.equation(supplement: none, numbering: default-eq-numbering)

  // Only strip the default numbering from unlabeled display equations;
  // explicit local numbering overrides (e.g. QED slot or custom tags) are left intact.
  show math.equation.where(block: true): it => {
    if default-eq-numbering != none and not it.has("label") and it.numbering == default-eq-numbering {
      counter(math.equation).update(n => calc.max(0, n - 1))
      math.equation(it.body, block: true, numbering: none)
    } else {
      it
    }
  }

  // Title page
  if title != none {
    v(14mm)
    align(center)[
      #text(font: heading-font, size: 28pt, weight: "bold", fill: primary-color, title)
      #if subtitle != none {
        v(0.6em)
        text(font: heading-font, size: 13.5pt, weight: "medium", fill: secondary-color, subtitle)
      }
      #if author != none {
        v(0.8em)
        text(font: heading-font, size: 11.5pt, fill: luma(80), author)
      }

      #v(1fr)
      #if logo != none { logo }
      #v(1.3fr)

      #if version != none or date != none {
        let bottom-items = ()
        if version != none { bottom-items.push(text(font: heading-font, size: 10pt, fill: luma(90), version)) }
        if date != none {
          let date-str = if type(date) == datetime { date.display("[year]-[month]-[day]") } else { str(date) }
          bottom-items.push(text(font: heading-font, size: 10pt, fill: luma(90), date-str))
        }
        bottom-items.join([ #h(1.2em) | #h(1.2em) ])
        v(8mm)
      }
    ]
    pagebreak(weak: true)
  }

  if theorems {
    show: show-theorems
    body
  } else {
    body
  }
}
