#import "@preview/cetz:0.4.2"
#import "../styles/theme.typ": *
#import "../styles/operator.typ": Im, Re, det, pm, rm

/// z-复平面连续谱定向、解析区域 D+/D- 划分及离散谱四元组映射示意图
#let ch5-discrete-spectrum(unit: 0.94cm) = {
  let w = 4.25
  let h = 2.95
  let r0 = 1.90

  // 选取第一象限外域代表点 z_n 及其对称四元组
  let r-out = 3.15
  let phi = 33deg
  let r-in = r0 * r0 / r-out

  let x-out = r-out * calc.cos(phi)
  let y-out = r-out * calc.sin(phi)
  let x-in = r-in * calc.cos(phi)
  let y-in = r-in * calc.sin(phi)

  let z-n = (x-out, y-out)
  let z-conj = (x-out, -y-out)
  let z-swap = (-x-in, y-in)
  let z-comp = (-x-in, -y-in)

  // 柔和学术配色：对应 D+ (粉红) 与 D- (浅蓝)
  let d-plus-fill = rgb("#f6d5da")
  let d-minus-fill = rgb("#d3e7f7")
  let map-stroke = (paint: accent.darken(15%), thickness: 0.65pt, dash: "dashed")
  let comp-stroke = (paint: ink.lighten(25%), thickness: 0.65pt, dash: "densely-dashed")

  [
    #set text(
      font: body-font,
      size: 8.5pt,
      fill: text-color,
      lang: "zh",
    )
    #cetz.canvas(length: unit, {
      import cetz.draw: *

      set-style(
        content: (padding: 2pt),
        mark: (fill: text-color, stroke: text-color),
      )

      // 1. 解析区域 D+ 与 D- 填充
      // D+: (|z|^2 - q_0^2) Im z > 0 (上外 + 下内)
      // D-: (|z|^2 - q_0^2) Im z < 0 (上内 + 下外)
      rect((-w, 0), (w, h), fill: d-plus-fill, stroke: none)
      rect((-w, -h), (w, 0), fill: d-minus-fill, stroke: none)
      arc((r0, 0), start: 0deg, stop: 180deg, radius: r0, mode: "CLOSE", fill: d-minus-fill, stroke: none)
      arc((-r0, 0), start: 180deg, stop: 360deg, radius: r0, mode: "CLOSE", fill: d-plus-fill, stroke: none)

      // 2. 坐标轴 (Re z, Im z) 及连续谱实轴部分定向 (D+ 恒在左侧)
      let axis-mark = (fill: text-color, stroke: text-color, length: 0.15, width: 0.11)
      line((-w - 0.35, 0), (w + 0.45, 0), stroke: 0.75pt + text-color, mark: (end: ">", ..axis-mark))
      line((0, -h - 0.3), (0, h + 0.35), stroke: 0.75pt + text-color, mark: (end: ">", ..axis-mark))

      // 实轴定向箭头：|x| > q_0 向右，|x| < q_0 向左
      let arrow-mark = (fill: text-color, stroke: text-color, length: 0.13, width: 0.13)
      line((-3.25, 0), (-3.0, 0), stroke: 0.75pt + text-color, mark: (end: ">", ..arrow-mark))
      line((-1.48, 0), (-1.34, 0), stroke: 0.75pt + text-color, mark: (start: ">", ..arrow-mark))
      line((0.85, 0), (1.0, 0), stroke: 0.75pt + text-color, mark: (start: ">", ..arrow-mark))
      line((3.15, 0), (3.4, 0), stroke: 0.75pt + text-color, mark: (end: ">", ..arrow-mark))

      // 3. 连续谱圆 C_0 : |z| = q_0 及其定向 (上半圆顺时针、下半圆逆时针，D+ 恒在左侧)
      circle((0, 0), radius: r0, stroke: 1.4pt + alert-color)
      let c-mark = (fill: alert-color, stroke: alert-color, length: 0.14, width: 0.13)
      // 上半圆顺时针箭头 (65deg -> 55deg)
      arc(
        (r0 * calc.cos(65deg), r0 * calc.sin(65deg)),
        start: 65deg,
        stop: 55deg,
        radius: r0,
        stroke: 1.4pt + alert-color,
        mark: (end: ">", ..c-mark),
      )
      // 下半圆逆时针箭头 (-65deg -> -55deg)
      arc(
        (r0 * calc.cos(-65deg), r0 * calc.sin(-65deg)),
        start: -65deg,
        stop: -55deg,
        radius: r0,
        stroke: 1.4pt + alert-color,
        mark: (end: ">", ..c-mark),
      )

      // 4. 离散谱四元组之间的映射关系指示线
      // (a) 复共轭 z -> z*
      line(z-n, z-conj, stroke: map-stroke, mark: (end: "stealth", fill: accent.darken(15%), stroke: accent.darken(15%), length: 0.14, width: 0.11))
      line(z-swap, z-comp, stroke: map-stroke, mark: (end: "stealth", fill: accent.darken(15%), stroke: accent.darken(15%), length: 0.14, width: 0.11))

      // (b) 换叶 z -> -q_0^2 / z (跨过 C_0 上方弧线，从右上方平滑入点)
      bezier(
        z-n,
        z-swap,
        (1.75, 2.85),
        (-0.70, 3.05),
        stroke: map-stroke,
        mark: (end: "stealth", fill: accent.darken(15%), stroke: accent.darken(15%), length: 0.14, width: 0.11),
      )

      // (c) 复合映射 z -> -q_0^2 / z* (过原点反演对跖)
      line(
        z-n,
        z-comp,
        stroke: comp-stroke,
        mark: (end: "stealth", fill: ink.lighten(25%), stroke: ink.lighten(25%), length: 0.14, width: 0.11),
      )

      // 5. 四个离散谱点（正方形标记，区分 D+ 与 D-）
      let pt-half = 0.055
      let draw-spec-pt(pos, fill-col) = {
        let (px, py) = pos
        rect(
          (px - pt-half, py - pt-half),
          (px + pt-half, py + pt-half),
          fill: fill-col,
          stroke: 0.6pt + ink,
        )
      }
      // s_11 零点 (位于 D+) 实心深色；s_22 零点 (位于 D-) 空心白底深框
      draw-spec-pt(z-n, ink)
      draw-spec-pt(z-comp, ink)
      draw-spec-pt(z-conj, white)
      draw-spec-pt(z-swap, white)

      // 原点小点
      circle((0, 0), radius: 0.035, fill: text-color, stroke: none)

      // 支点 z = ±i q_0 (此处 det Y_± = 0)
      circle((0, r0), radius: 0.045, fill: alert-color.darken(25%), stroke: none)
      circle((0, -r0), radius: 0.045, fill: alert-color.darken(25%), stroke: none)

      // 6. 标注文本
      // 坐标轴与关键刻度
      content((w + 0.5, 0), anchor: "west", $Re z$)
      content((0, h + 0.4), anchor: "south", $Im z$)
      content((0.08, -0.08), anchor: "north-west", text(size: 7.5pt, fill: luma(80))[$O$])
      content((-r0 - 0.06, -0.1), anchor: "north-east", text(size: 7.5pt)[$-q_(0)$])
      content((r0 + 0.06, -0.1), anchor: "north-west", text(size: 7.5pt)[$q_(0)$])

      // 区域与轮廓标注
      content((-3.55, 2.40), text(size: 9.5pt, fill: alert-color.darken(25%), weight: "bold")[$D^(+)$])
      content((-3.55, -2.40), text(size: 9.5pt, fill: secondary-color.darken(25%), weight: "bold")[$D^(-)$])
      content((0.34, 1.48), text(size: 9pt, fill: secondary-color.darken(25%), weight: "bold")[$D^(-)$])
      content((0.58, -0.56), text(size: 9pt, fill: alert-color.darken(25%), weight: "bold")[$D^(+)$])
      content((-1.42, -1.42), anchor: "north-east", text(size: 8pt, fill: alert-color.darken(10%))[$C_(0): abs(z) = q_(0)$ (连续谱/支割线)])

      // 支点与谱叶标注
      content((0.14, 1.92), anchor: "south-west", text(size: 7.2pt, fill: alert-color.darken(25%))[$rm(i) q_(0)$])
      content((0.22, -1.97), anchor: "north-west", text(size: 7.2pt, fill: alert-color.darken(25%))[$-rm(i) q_(0)$])
      content((-3.92, 1.82), anchor: "west", text(size: 7.2pt, fill: alert-color.darken(20%))[第一张叶 $abs(z) > q_(0)$])
      content((0.62, -1.16), anchor: "center", text(size: 7.2pt, fill: alert-color.darken(20%))[#align(center)[第二张叶 \ $abs(z) < q_(0)$]])

      // 离散谱点标注
      content((x-out + 0.1, y-out + 0.06), anchor: "south-west", $z_(n)$)
      content((x-out + 0.12, -y-out - 0.04), anchor: "north-west", $z_(n)^(ast)$)
      content((-x-in - 0.10, y-in - 0.04), anchor: "east", text(size: 8pt)[$-q_(0)^(2) / z_(n)$])
      content((-x-in + 0.06, -y-in - 0.12), anchor: "north", text(size: 8pt)[$-q_(0)^(2) / z_(n)^(ast)$])

      // 映射关系标签
      content((x-out + 0.12, 0.58), anchor: "west", text(size: 7.5pt, fill: accent.darken(20%))[共轭 $z |-> z^(ast)$])
      content((1.60, 2.45), anchor: "south", text(size: 7.5pt, fill: accent.darken(20%))[换叶 $z |-> -q_(0)^(2) / z$])
      content((0.78, 0.55), angle: phi, anchor: "south", text(size: 7.0pt, fill: ink.lighten(15%))[#align(center)[复合 \ $z |-> -q_(0)^(2) \/ z^(ast)$]])

      // 图例与读图说明
      let legend-sq = 0.06
      rect((-3.95, -3.20), (-3.95 + 2 * legend-sq, -3.20 + 2 * legend-sq), fill: ink, stroke: 0.6pt + ink)
      content((-3.77, -3.14), anchor: "west", text(size: 7.0pt)[实心: $s_(1 1)$ 的 $D^(+)$ 零点 $xi_(n)$])
      rect((-3.95, -3.56), (-3.95 + 2 * legend-sq, -3.56 + 2 * legend-sq), fill: white, stroke: 0.6pt + ink)
      content((-3.77, -3.50), anchor: "west", text(size: 7.0pt)[空心: $s_(2 2)$ 的 $D^(-)$ 零点 $xi_(n)^(ast)$])
      content((-3.95, -3.76), anchor: "north-west", text(size: 7.0pt)[叶 I: $abs(z) > q_(0)$ ($lambda \/ k -> 1$); 叶 II: $abs(z) < q_(0)$ ($lambda \/ k -> -1$); 沿 $C_(0)$ 粘合 ($lambda |-> -lambda$)])
      content((-3.95, -4.14), anchor: "north-west", text(size: 7.0pt)[$Sigma = RR union C_(0)$ 定向使 $D^(+)$ 恒在左侧; 支点 $z = plus.minus rm(i) q_(0)$ 处 $det Y_(pm) = 0$])
    })
  ]
}
