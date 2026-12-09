#import "@preview/cetz:0.4.2"
#import "../styles/theme.typ": *
#import "../styles/operator.typ": specvar

/// 第 3 章四种约化的特征值配对：本地/逆空间/逆时间/逆时空
#let ch3-reduction-pairing(unit: 0.92cm) = {
  [
    #set text(font: body-font, size: 7.8pt, fill: text-color, lang: "zh")
    #cetz.canvas(length: unit, {
      import cetz.draw: *

      set-style(content: (padding: 1.5pt), mark: (fill: text-color, stroke: text-color))

      let panel(center, title, draw-points) = {
        let (cx, cy) = center
        let w = 2.35
        let h = 1.75
        rect((cx - w / 2, cy - h / 2), (cx + w / 2, cy + h / 2), stroke: 0.5pt + luma(180), fill: white)
        line((cx - w / 2 + 0.15, cy), (cx + w / 2 - 0.15, cy), stroke: 0.6pt + text-color, mark: (end: ">", length: 0.10, width: 0.08))
        line((cx, cy - h / 2 + 0.12), (cx, cy + h / 2 - 0.12), stroke: 0.6pt + text-color, mark: (end: ">", length: 0.10, width: 0.08))
        content((cx, cy + h / 2 + 0.10), anchor: "south", text(size: 8pt, weight: "bold")[#title])
        draw-points(cx, cy)
      }

      let dot(pos, filled: true) = {
        let (x, y) = pos
        circle((x, y), radius: 0.055, fill: if filled { ink } else { white }, stroke: 0.5pt + ink)
      }
      let pair-line(a, b, dash: "dashed") = {
        line(a, b, stroke: (paint: accent.darken(10%), thickness: 0.6pt, dash: dash))
      }

      panel((-3.0, 1.75), [局部 NLS: $(specvar, specvar^(ast))$], (cx, cy) => {
        let a = (cx + 0.55, cy + 0.50)
        let b = (cx + 0.55, cy - 0.50)
        dot(a); dot(b, filled: false)
        pair-line(a, b)
        content((a.at(0) + 0.10, a.at(1)), anchor: "west", $specvar$)
        content((b.at(0) + 0.10, b.at(1)), anchor: "west", $specvar^(ast)$)
      })

      panel((0.2, 1.75), [逆空间: $(specvar, -specvar^(ast))$], (cx, cy) => {
        let a = (cx + 0.55, cy + 0.50)
        let b = (cx - 0.55, cy + 0.50)
        dot(a); dot(b, filled: false)
        pair-line(a, b)
        content((a.at(0), a.at(1) + 0.10), anchor: "south", $specvar$)
        content((b.at(0), b.at(1) + 0.10), anchor: "south", $-specvar^(ast)$)
      })

      panel((-3.0, -1.35), [逆时间: $(specvar, -specvar)$], (cx, cy) => {
        let a = (cx + 0.55, cy + 0.50)
        let b = (cx - 0.55, cy - 0.50)
        dot(a); dot(b, filled: false)
        pair-line(a, b)
        content((a.at(0) + 0.10, a.at(1)), anchor: "west", $specvar$)
        content((b.at(0) - 0.10, b.at(1)), anchor: "east", $-specvar$)
      })

      panel((0.2, -1.35), [逆时空: 独立谱点], (cx, cy) => {
        let a = (cx + 0.55, cy + 0.50)
        let b = (cx - 0.45, cy - 0.45)
        dot(a); dot(b, filled: false)
        content((a.at(0) + 0.10, a.at(1)), anchor: "west", $specvar$)
        content((b.at(0) - 0.10, b.at(1)), anchor: "east", $overline(specvar)$)
      })
    })
  ]
}