# Riemann-Hilbert 笔记

个人硕士期间学习 Riemann-Hilbert (RH) 方法的笔记, 涵盖零边界 (ZC), 非零边界 (NZC) 与非局部 (nonlocal) NLS 方程的求解与反散射分析.

因整理时间有限, 难免存在疏漏, 如有发现欢迎提交 [issue](https://github.com/IceySwan/RH-Note/issues).

This is my RH notebook covering Riemann-Hilbert problems, second- and third-order NLS equations, and their reductions.

## 目录结构

```text
.
├── contents/       # 正文与附录
├── figures/        # 插图与封面
├── latex/          # 原 LaTeX 源码, 不再维护
├── scripts/        # 公式格式化与结构盘点工具
├── styles/         # Typst 模板, 源码见 https://github.com/IceySwan/typ-note
├── AGENTS.md       # 仓库工作范围与验证规范
├── CHANGELOG.md    # 更新日志
├── notation.md     # 数学记号规范
├── README.md       # 项目说明
├── reference.bib   # 参考文献
├── RH.typ          # Typst 主文档
└── TYPST-STYLE.md  # Typst 数学源码排版规范
```

## 写作与数学记号规范

活跃 Typst 源码遵循以下规范文件:

- [AGENTS.md](AGENTS.md): 仓库工作范围, 约定与编译验证流程
- [notation.md](notation.md): RH 核心数学记号, `specvar`/`overline(...)` 谱数据区分及共享算符约定
- [TYPST-STYLE.md](TYPST-STYLE.md): 块级展示公式, 算符与因子间距, 括号化上下标, 箭头与矩阵对齐规范

常用辅助检查命令:

```powershell
# 检查数学源码格式与未括弧上下标
python scripts/format_math.py contents/*.typ figures/*.typ

# 导出编译后的公式与标签结构盘点
python scripts/rh_inventory.py --out .build/inventory.json
```

## Todo

1. 补充典型孤子解与渐近行为分析
2. 完善并启用附录 A (`contents/App-1-spectral-waveform.typ`) 与章节插图

## License

除特别说明外, 本仓库中由作者编写的构建脚本, 转换工具和项目样式代码使用 MIT License 发布.

笔记正文内容使用 Creative Commons Attribution-NonCommercial-ShareAlike 4.0 International License (CC BY-NC-SA 4.0) 发布, 包括 `contents/`, `latex/` 以及由这些源码生成的 PDF 文档.
