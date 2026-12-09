#import "@preview/cetz:0.4.2"
#import "/styles/theme.typ": primary-color, secondary-color

/// 封面视觉：透明底上的一系列层叠包络孤子行波 (NLS Envelope Traveling Waves)
#let envelope-waves(width: 150mm, height: 82mm) = {
  let w-cm = width / 1cm
  let h-cm = height / 1cm

  let wave-back = secondary-color
  let wave-front = primary-color

  cetz.canvas(length: 1cm, {
    import cetz.draw: *

    // 固定画布边界，透明无底色
    rect((0, 0), (w-cm, h-cm), fill: none, stroke: none)

    let n-slices = 24
    let n-pts = 180
    let y-top = h-cm * 0.68
    let y-bot = h-cm * 0.24
    let sech(u) = 1.0 / calc.cosh(u)

    for i in range(n-slices) {
      let s = i / (n-slices - 1)
      let y0 = y-top - s * (y-top - y-bot)
      // 随时间切片平滑右移的行波包络 + 相位推进
      let x-center = w-cm * (0.42 + 0.16 * s)
      let phase = 0.35 + 1.15 * s
      let amp = h-cm * 0.24 * (0.85 + 0.15 * calc.sin(s * calc.pi))

      let pts = range(n-pts + 1).map(k => {
        let x = w-cm * k / n-pts
        let u = (x - x-center) / (w-cm * 0.085)
        let env1 = sech(0.62 * u)
        let env2 = 0.34 * sech(0.75 * (u - 1.25))
        let wval = env1 * calc.cos(1.85 * u - phase) + env2 * calc.sin(1.40 * (u - 0.45) - 0.6 * phase)
        (x, y0 + amp * wval)
      })

      // 后排浅钢蓝渐变为前排深学术藏青，在白底上层次清晰
      let col = color.mix(
        (wave-back, (1 - s) * 100%),
        (wave-front, s * 100%),
      )
      let alpha = 40% + s * 52%
      let lw = 0.45pt + s * 0.35pt

      line(..pts, stroke: (paint: col.transparentize(100% - alpha), thickness: lw))
    }
  })
}
