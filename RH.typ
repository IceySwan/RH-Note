#import "/styles/lib.typ": appendix, frontmatter, mainmatter, math-note
#import "/figures/cover.typ": envelope-waves

#show: math-note.with(
  title: "Riemann-Hilbert 学习笔记",
  subtitle: "利用反散射数据对称关系初探局部与非局部动力系统",
  author: "Icey Swan",
  date: datetime.today(),
  version: "beta-0.3.8",
  logo: envelope-waves(),
  lang: "zh",
)
#frontmatter[
  #include "contents/0-preface.typ"
  #pagebreak()
  #outline(title: [目录], depth: 2, indent: auto)
]
#mainmatter[
  #include "contents/1-pre-knowledges.typ"
  #include "contents/2-RH-solve-ZC-NLS.typ"
  #include "contents/3-Inverse-space-time-NLS.typ"
  #include "contents/4-3d-Inverse-NLS.typ"
  #include "contents/5-NZC-NLS.typ"
]
// #appendix[
//   #include "contents/App-1-spectral-waveform.typ"
// ]
#bibliography("reference.bib", title: [参考文献])
