#import "/styles/lib.typ": *
#import "/figures/ch5-discrete-spectrum.typ": ch5-discrete-spectrum

= RH 方法求解非零边界 NLS 方程

本章节对应范恩贵第六章, 非零背景的求解和第 #ref(<ch2-chap-ZC-NLS>, supplement: none) 章有很多部分极为相似, 读者可反复对比阅读.

相比于零边界问题, 非零边界在求解渐近谱问题时除了谱参数 $k$, 对角化谱参数矩阵还会出现特征值 $lambda$, 它满足 $lambda^(2) = k^(2) + q_(0)^(2)$, 通常为 $k$ 的多值函数. 为避免在 Riemann 面上讨论反散射的复杂性, Zakharov 和 Shabat 引入一致化变换 $z = k + lambda$, 反解为
$
  k(z) = 1 / 2 (z - q_(0)^(2) / z), quad lambda(z) = 1 / 2 (z + q_(0)^(2) / z),
$
二者均为 $z$ 的单值函数. 此时 $z -> infinity$ 对应第一张叶 ($lambda / k -> 1$) 的 $k -> infinity$, $z -> 0$ 对应第二张叶 ($lambda / k -> -1$) 的 $k -> infinity$; 支点 $k = plus.minus rm(i) q_(0)$ 映为 $z = plus.minus rm(i) q_(0)$, 支割线映为圆 $abs(z) = q_(0)$. 后文将在此 $z$ 平面上讨论反散射或 RH 问题. 本部分和范恩贵第六章行文思路类似, 但修改符号使其更加易读.

在正式开始之前, 我们简单梳理一下求解非零边界 NLS 方程的大致思路: 如何处理复杂的渐近边界条件, 以及如何消除谱参数的多值性.

#block(
  fill: accent-tint,
  stroke: (left: 3pt + secondary-color),
  inset: 1em,
  radius: 4pt,
  width: 100%,
)[
  #text(font: heading-font, weight: "bold", fill: primary-color)[大致思路]

  考虑非零边界的 NLS 方程,
  $
    rm(i) q_(t) + q_(x x) + 2 q abs(q)^(2) & = 0, \
            lim_(x -> pm infinity) q(x, t) & = q_(pm) rm(e)^(2 rm(i) q_(0)^(2) t)
  $
  其中 $abs(q_(pm)) = q_(0) > 0$. 它的 Lax 对为
  $
    Phi_(x) = U Phi, quad U = rm(i) k sigma_(3) + Q, \
    Phi_(t) = V Phi, quad V = -2 rm(i) k^(2) sigma_(3) + rm(i) sigma_(3) (Q_(x) - Q^(2)) - 2 k Q,
  $
  其中 $Q = mat(0, q; -q^(ast), 0)$.
  我们分三步将该问题转化为标准的 RH 问题:

  Step1: 为消除边界条件中关于时间 $t$ 的依赖, 做规范变换 $q = hat(q) rm(e)^(2 rm(i) q_(0)^(2) t), Phi = rm(e)^(rm(i) q_(0)^(2) t sigma_(3)) hat(Phi)$, 则原方程化为
  $
    rm(i) hat(q)_(t) + hat(q)_(x x) + 2 hat(q) (abs(hat(q))^(2) - q_(0)^(2)) & = 0, \
                                         lim_(x -> pm infinity) hat(q)(x, t) & = q_(pm),
  $
  记 $hat(Q) = mat(0, hat(q); -hat(q)^(ast), 0)$. 此时边界条件与 $t$ 无关, 对应的 Lax 对为
  $
    hat(Phi)_(x) & = X hat(Phi), quad X = rm(i) k sigma_(3) + hat(Q), \
    hat(Phi)_(t) & = T hat(Phi), quad T = -2 k X + rm(i) sigma_(3)(hat(Q)_(x) - hat(Q)^(2) - q_(0)^(2) I).
  $

  Step2: 此时虽消去 $t$, 但空间部分仍存在 $x$. 故我们取 $x -> pm infinity$ 的渐近状态, 此时位势矩阵变为常数矩阵, 得到渐近谱问题
  $
    Phi_(x) & = X_(pm) Phi, quad X_(pm) = rm(i) k sigma_(3) + Q_(pm), \
    Phi_(t) & = T_(pm) Phi, quad T_(pm) = -2 k X_(pm), quad Q_(pm) = mat(0, q_(pm); -q_(pm)^(ast), 0).
  $
  为表示方便, 我们仍然记 $hat(q) = q, hat(Phi) = Phi$, 但需要注意变换前后 $q, Phi$ 的含义不同. 求解渐近矩阵 $X_(pm)$ 的特征值, 会得到 $pm rm(i) lambda$, 其中 $lambda = sqrt(k^(2) + q_(0)^(2))$.

  Step3: 引入一致化变换 $z = k + lambda$ (其逆为 Joukowsky 变换), 在 Riemann 面上消去多值问题, 然后即可进入零边界问题的 RH 求解流程.
  $lambda$ 是关于 $k$ 的多值函数, 直接在 $k$-复平面上讨论解析性极为困难. 因此引入 Riemann 面使其单值化, 利用一致化变换 $z = k + lambda$ 将 Riemann 面映射到标准的复 $z$-平面上 (其逆变换即为 Joukowsky 变换).

  至此, 即可完全套用零边界问题的 RH 求解流程.
]

== 非零边界的 NLS 方程

考虑非零边界的 NLS 方程,
$
  rm(i) q_(t) + q_(x x) + 2 q abs(q)^(2) = 0,
$ <ch5-eq-NLS>
$
  lim_(x -> pm infinity) q(x, t) = q_(pm) rm(e)^(2 rm(i) q_(0)^(2) t)
$
其中 $q_(pm)$ 与 $t$ 无关且 $abs(q_(pm)) = q_(0) > 0$. @ch5-eq-NLS 的 Lax 对为,
$
  Phi_(x) = U Phi, quad U = rm(i) k sigma_(3) + Q, \
  Phi_(t) = V Phi, quad V = -2 rm(i) k^(2) sigma_(3) + rm(i) sigma_(3) (Q_(x) - Q^(2)) - 2 k Q,
$ <ch5-eq-Lax>
其中 $Q = mat(0, q; -q^(ast), 0)$.

接下来我们考虑如何将边界条件转化为与 $t$ 无关的形式, 同时为了使得渐近谱问题的时空矩阵出现线性关系, 还需对 Lax 对也做适当调整.

#proposition[
  做变换
  $
    q -> hat(q) rm(e)^(2 rm(i) q_(0)^(2) t), quad Phi -> rm(e)^(rm(i) q_(0)^(2) t sigma_(3)) hat(Phi),
  $
  则 NLS 方程 @ch5-eq-NLS 和边界条件化为
  $
    rm(i) hat(q)_(t) + hat(q)_(x x) + 2 hat(q) (abs(hat(q))^(2) - q_(0)^(2)) = 0,
  $ <ch5-eq-NLS-gauged>
  $
    lim_(x -> pm infinity) hat(q)(x, t) = q_(pm),
  $ <ch5-eq-boundary-gauged>
  对应的 Lax 对为
  $
    hat(Phi)_(x) = X hat(Phi), quad hat(Phi)_(t) = T hat(Phi),
  $ <ch5-eq-Lax-gauged>
  其中
  $
    X = rm(i) k sigma_(3) + hat(Q), quad T = -2 k X + rm(i) sigma_(3)(hat(Q)_(x) - hat(Q)^(2) - q_(0)^(2) I).
  $
]

#remark[
  注意到 $X$ 与 $U$ 在相应场变量下同形, $T$ 在共轭后多出 $-rm(i) q_(0)^(2) sigma_(3)$, 因此变换前后 Lax 对的空间部分不变, 时间部分仅相差一个常数项, 这提醒我们在求解非零边界问题时可以直接使用变换前的空间部分, 而时间部分则需要进行适当调整.
]

#proof[
  先看方程. 设 $q = u rm(e)^(2 rm(i) alpha t)$, 其中 $alpha in RR$, 代入 @ch5-eq-NLS 得
  $
    & rm(i) u_(t) rm(e)^(2 rm(i) alpha t) - 2 alpha u rm(e)^(2 rm(i) alpha t) + u_(x x) rm(e)^(2 rm(i) alpha t) + 2 u rm(e)^(2 rm(i) alpha t) abs(u rm(e)^(2 rm(i) alpha t))^(2) = 0, \
    & ==> rm(i) u_(t) + u_(x x) + 2 u (abs(u)^(2) - alpha) = 0.
  $ <ch5-eq-NLS-scaled>
  取 $alpha = q_(0)^(2)$ 即得 @ch5-eq-NLS-gauged. 再看 Lax 对. 记 $hat(Q) = mat(0, u; -u^(ast), 0)$,
  $
    X = rm(i) k sigma_(3) + hat(Q), quad T = -2 k X + rm(i) sigma_(3)(hat(Q)_(x) - hat(Q)^(2) - q_(0)^(2) I).
  $
  直接计算相容性 $X_(t) - T_(x) + [X, T] = 0$, 其 $(1, 2)$ 元为
  $
    -rm(i) [rm(i) u_(t) + u_(x x) + 2 u(abs(u)^(2) - q_(0)^(2))],
  $
  $(2, 1)$ 元为 $-rm(i) [rm(i) u_(t) + u_(x x) + 2 u(abs(u)^(2) - q_(0)^(2))]^(ast)$ (即 $(1, 2)$ 元的相反共轭). 故相容性恰好等价于 @ch5-eq-NLS-gauged, 即 @ch5-eq-Lax-gauged 确为该方程的 Lax 对. 这里不再沿用先设 $Phi -> rm(e)^(rm(i) beta t sigma_(3)) hat(Phi)$ 再取 $alpha = beta$ 的写法: 空间部分的对角规范要求 $beta = -alpha$, 而时间部分还会多出与 $Q$ 成比例的项; 直接验证相容性更简洁, 也不会遗漏该差异.
]

对于方程 @ch5-eq-NLS-scaled (其中 $alpha = q_(0)^(2)$), 其边界条件为
$
  lim_(x -> pm infinity) u(x, t) = u_(pm),
$ <ch5-eq-boundary-scaled>
其中 $u_(pm)$ 为与 $x, t$ 无关的常数, 且 $abs(u_(pm)) = u_(0) = q_(0) > 0$, 因此 $u_(pm) = q_(0) rm(e)^(rm(i) psi_(pm))$, 即两端渐近状态仅差一个相位. 这里用 $psi_(pm)$ 表示边界相位, 以免与后文 Jost 函数中的 $theta(z)$ 混淆. 基于此, 渐近 Lax 对为
$
  tilde(Phi)_(x) & = mat(rm(i) k, u_(pm); -u_(pm)^(ast), -rm(i) k) tilde(Phi) = X_(pm) tilde(Phi), \
  tilde(Phi)_(t) & = mat(
                     -2 rm(i) k^(2) + rm(i) (abs(u_(0))^(2) - q_(0)^(2)), -2 k u_(pm);
                     2 k u_(pm)^(ast), 2 rm(i) k^(2) - rm(i) (abs(u_(0))^(2) - q_(0)^(2));
                   ) tilde(Phi) = T_(pm) tilde(Phi).
$
由于 $abs(u_(0)) = q_(0)$, 对角元中的 $abs(u_(0))^(2) - q_(0)^(2)$ 为零, 故 $T_(pm) = -2 k X_(pm)$, 二者具有线性关系. 这正是后文渐近谱问题的来源.

== Riemann 面和单值化坐标

令 $x -> pm infinity$, 并利用边值条件 @ch5-eq-boundary-gauged, 可得
$
  lim_(x -> pm infinity) (Q_(x) - Q^(2) - q_(0)^(2) I) = 0
$
可得到渐近谱问题
$
  Phi_(x) = X_(pm) Phi, quad Phi_(t) = T_(pm) Phi,
$ <ch5-eq-Lax-asymptotic>
其中
$
  X_(pm) = rm(i) k sigma_(3) + Q_(pm), quad T_(pm) = -2 k X_(pm), Q_(pm) = mat(0, q_(pm); -q_(pm)^(ast), 0).
$
对 $X_(pm)$ 求特征值, 可得特征方程
$
  det(specvar I - X_(pm)) = (specvar - rm(i) k)(specvar + rm(i) k) + q_(0)^(2) = 0 ==> -specvar^(2) = k^(2) + q_(0)^(2)
$
易见 $X_(pm)$ 存在两个特征值 $specvar = pm rm(i) lambda$, 其中 $lambda^(2) = k^(2) + q_(0)^(2)$. 这里面临两个问题
+ $k in CC ==> lambda$ 为 $k$ 的多值函数,
+ 在谱曲面 $cal(S) = lr({(k, lambda) mid(|) lambda^(2) = k^(2) + q_(0)^(2)})$ 上, $lambda$ 是单值坐标函数.
在 Riemann 面上讨论反散射问题较为复杂, 为避免多值性和 Riemann 面的复杂性, 可引入一个一致化参数 $z$, 使得从参数 $k$ 的复平面转移到 $z$ 的复平面上进行讨论 RH 问题.

为此, 首先考虑方程
$
  lambda^(2) = k^(2) + q_(0)^(2) = (k + rm(i) q_(0))(k - rm(i) q_(0))
$ <ch5-eq-dispersion-relation>
决定的 Riemann 面, 其由支割线 $[-rm(i) q_(0), rm(i) q_(0)]$ 割开的两张 $k$-平面 $cal(S)_(1), cal(S)_(2)$ 组成, 其中支点为 $k = pm rm(i) q_(0)$. 在这样的 Riemann 面上, $lambda$ 为 $k$ 的单值函数, 由两个单值解析分支组成, 函数值相差一个负号, 因此可以在 $cal(S)_(1)$ 上引入局部极坐标, 有
$
  k + rm(i) q_(0) = r_(1) rm(e)^(rm(i) theta_(1)), quad k - rm(i) q_(0) = r_(2) rm(e)^(rm(i) theta_(2)), quad theta_(1), theta_(2) in RR,
$ <ch5-eq-branch-polar>

#remark[
  极角按支割连续选取. 在第一张叶上选取无穷远处满足 $lambda / k -> 1$ 的分支, 第二张叶取其负值.
]

则可以写出 Riemann 面上的两个单值解析分支函数
$
  lambda(k) = cases(
    sqrt(r_(1) r_(2)) rm(e)^(rm(i) (theta_(1) + theta_(2)) / 2) & quad k in cal(S)_(1),
    -sqrt(r_(1) r_(2)) rm(e)^(rm(i) (theta_(1) + theta_(2)) / 2) & quad k in cal(S)_(2),
  )
$
和
$
  Im(lambda(k)) = cases(
    sqrt(r_(1) r_(2)) sin((theta_(1) + theta_(2)) / 2) & quad k in cal(S)_(1),
    -sqrt(r_(1) r_(2)) sin((theta_(1) + theta_(2)) / 2) & quad k in cal(S)_(2),
  )
$
定义单值化变量
$
  z = k + lambda,
$ <ch5-eq-uniformization>
则由 @ch5-eq-dispersion-relation 可得
$
  lambda^(2) = k^(2) + q_(0)^(2) = (z - k)^(2) ==> q_(0)^(2) = z^(2) - 2 z k ==> k(z) = 1 / 2 (z - q_(0)^(2) / z).
$ <ch5-eq-k-inverse>
写 $z = R rm(e)^(rm(i) phi)$ (以下 $R, phi$ 均指 $z$ 平面), 则 $Im(k) = (R + q_(0)^(2) / R) sin(phi) / 2$, $Im(lambda) = (R - q_(0)^(2) / R) sin(phi) / 2$. 对 $z$ 平面而言, 第一张叶 (即 $lambda / k -> 1$ 的分支) 对应外部 $R > q_(0)$, 第二张叶 (即 $lambda / k -> -1$ 的分支) 对应内部 $0 < R < q_(0)$; 两叶沿圆 $C_(0): abs(z) = q_(0)$ 粘合. 因此:

+ 将 $cal(S)_(1)$ 的 $Im(k) > 0$ 和 $cal(S)_(2)$ 的 $Im(k) < 0$ 对应到 $z$ 平面上 $Im(lambda) > 0$,
+ 将 $cal(S)_(1)$ 的 $Im(k) < 0$ 和 $cal(S)_(2)$ 的 $Im(k) > 0$ 对应到 $z$ 平面上 $Im(lambda) < 0$.
+ 将两张叶上的支割线 $[-rm(i) q_(0), rm(i) q_(0)]$ 映为 $z$ 平面上的圆 $C_(0) = {z in CC : abs(z) = q_(0)}$; 等价地, 圆 $C_(0)$ 在 $lambda(z) = (z + q_(0)^(2) / z) / 2$ 下二重覆盖 $lambda$ 平面的割线 $[-q_(0), q_(0)]$. 第一张叶映为 $abs(z) > q_(0)$, 第二张叶映为 $abs(z) < q_(0)$.
对 $lambda(z) = 1 / 2 (z + q_(0)^(2) / z)$ 利用 Joukowsky 变换

#definition[Joukowsky 变换][
  设 $z$ 为复平面 $CC$ 上的复变量, Joukowsky 变换是一个定义在去掉原点的复平面 $CC without {0}$ 上的解析函数, 其标准形式定义为:
  $
    w = f(z) = z + 1 / z
  $
  在更一般的流体力学应用中, 常引入一个非零实常数 $c > 0$, 其一般形式定义为:
  $
    w = f(z) = z + c^(2) / z
  $
  该变换除了在临界点 $z = pm c$ 处导数为零外, 在定义域内处处是一个共形映射.
]

/*
下面是 Joukowsky 变换的 mma 代码
Manipulate[
Module[{f, c, R, z, plotZ, plotW}, c = 1;
 f[zVar_] := zVar + c^2/zVar;
 (*计算半径, 强制圆通过 z=c*)
 R = Abs[c - (x0 + I y0)];
 z[t_] := (x0 + I y0) + R Exp[I t];

 plotZ =
  ParametricPlot[ReIm[z[t]], {t, 0, 2 Pi}, PlotStyle -> {Thick, Blue},
    PlotRange -> {{-3, 3}, {-3, 3}}, GridLines -> Automatic,
   Epilog -> {Red, PointSize[0.02], Point[{{c, 0}, {-c, 0}}], Black,
     PointSize[0.02], Point[{x0, y0}]}, PlotLabel -> "z-平面 (红点为临界点 c)"];
 plotW =
  ParametricPlot[ReIm[f[z[t]]], {t, 0, 2 Pi},
   PlotStyle -> {Thick, Red}, PlotRange -> {{-3, 3}, {-3, 3}},
   GridLines -> Automatic, PlotLabel -> "w-平面 (变换后形状)"];
 GraphicsRow[{plotZ, plotW}, ImageSize -> 700]
 ],
(*定义滑动条*)
Style["调整圆心位置以改变翼型:", Bold], {{x0, -0.1, "圆心 x 坐标 (厚度)"}, -0.5, 0,
 Appearance -> "Labeled"}, {{y0, 0.15, "圆心 y 坐标 (弯度)"}, -0.5, 0.5,
 Appearance -> "Labeled"}
]
*/

$
  lambda(z) = (z^(2) + q_(0)^(2)) / (2 z) = (abs(z)^(2) z + q_(0)^(2) z^(ast)) / (2 abs(z^(2))) = ((abs(z)^(2) - q_(0)^(2)) z + q_(0)^(2) (z + z^(ast))) / (2 abs(z)^(2)) = 1 / (2 abs(z)^(2)) [(abs(z)^(2) - q_(0)^(2)) z + 2 q_(0)^(2) Re(z)].
$
故
$
  Im(lambda(z)) = 1 / (2 abs(z)^(2)) (abs(z)^(2) - q_(0)^(2)) Im(z).
$
因此 $Im(lambda)$ 的符号完全由 $(abs(z)^(2) - q_(0)^(2)) Im z$ 决定, 这正是下面 $D^(pm)$ 的定义. 易见 Joukowsky 变换具有如下映射性质:
+ 将 $Im(lambda) > 0$ 对应到 $D^(+) = {z in CC : (abs(z)^(2) - q_(0)^(2)) Im z > 0}$;
+ 将 $Im(lambda) < 0$ 对应到 $D^(-) = {z in CC : (abs(z)^(2) - q_(0)^(2)) Im z < 0}$;
+ 将 $k$ 平面的支割线 $[-rm(i) q_(0), rm(i) q_(0)]$ 映为圆 $C_(0) = {z in CC : abs(z) = q_(0)}$; 等价地, 圆 $C_(0)$ 在 $lambda(z)$ 下二重覆盖 $lambda$ 平面的割线 $[-q_(0), q_(0)]$ (Joukowsky 变换把圆周压成实轴段).
对于 $k in cal(S)_(1)$ 有
$
  z = k + sqrt(k^(2) + q_(0)^(2)) = k + k(1 + q_(0)^(2) / (2 k^(2)) + O(k^(-4))) = 2 k + q_(0)^(2) / (2 k) + O(k^(-3)) -> infinity, quad k -> infinity,
$
对于 $k in cal(S)_(2)$ 有
$
  z = k - sqrt(k^(2) + q_(0)^(2)) = k - k(1 + q_(0)^(2) / (2 k^(2)) + O(k^(-4))) = -q_(0)^(2) / (2 k) + o(k^(-1)) -> 0, quad k -> infinity,
$
因此, 对于 $k -> infinity$, $z$ 有两种渐近状态:
$
  z in cal(S)_(1) : k -> infinity ==> z -> infinity, quad z in cal(S)_(2) : k -> infinity ==> z -> 0.
$

== Jost 函数性质

=== Jost 函数

以下假定两端扰动光滑速降, 需要 $Q_(x)$ 的极限时也采用导数衰减条件. 连续谱 $Sigma = RR union C_(0)$ 定向使 $D^(+)$ 总在左侧: 实轴上 $abs(x) > q_(0)$ 向右、$abs(x) < q_(0)$ 向左; 圆 $C_(0)$ 上半顺时针、下半逆时针 (见 @ch5-fig-discrete-spectrum). 逆问题假定零点简单, 连续谱无谱奇点, 并采用背景分支点处由 Jost 解给出的可积边界行为. 分支点 $z = pm rm(i) q_(0)$ 处 $det Y_(pm) = 0$, 对角化与含 $Y_(pm)^(-1)$ 的公式仅在其余点使用.

矩阵 $X_(pm)$ 具有两个特征值 $pm rm(i) lambda$, $T_(pm)$ 具有两个特征值 $mp 2 rm(i) k lambda$, 且 $X_(pm), T_(pm)$ 可利用同一矩阵对角化使得
$
  X_(pm) = Y_(pm) (rm(i) lambda sigma_(3)) Y_(pm)^(-1), quad T_(pm) = Y_(pm) (-2 rm(i) k lambda sigma_(3)) Y_(pm)^(-1),
$ <ch5-eq-Lax-diagonalization>
其中
$
  Y_(pm) = mat(
    1, (rm(i) q_(pm)) / z;
    (rm(i) q_(pm)^(ast)) / z, 1;
  ).
$
直接计算得 $det Y_(pm) = 1 + q_(0)^(2) / z^(2) =: gamma$, 故 $Y_(pm)$ 仅在支点 $z = pm rm(i) q_(0)$ 处退化; 后文凡出现 $Y_(pm)^(-1)$ 之处均默认 $z != 0, pm rm(i) q_(0)$.

#proof[
  这里我们做变形 $X_(pm) Y_(pm) = Y_(pm) (rm(i) lambda sigma_(3))$ 来进行验证
  $
    "LHS" & = mat(rm(i) k, q_(pm); -q_(pm)^(ast), -rm(i) k) mat(1, (rm(i) q_(pm)) / z; (rm(i) q_(pm)^(ast)) / z, 1) \
          & = mat(
              rm(i) k + (rm(i) q_(pm) q_(pm)^(ast)) / z, (rm(i)^(2) k q_(pm)) / z + q_(pm);
              (-rm(i)^(2) k q_(pm)^(ast)) / z - q_(pm)^(ast), -rm(i) k - (rm(i) q_(pm) q_(pm)^(ast)) / z;
            )
  $
  (11) 位置由 Joukowsky 变换和 @ch5-eq-k-inverse 得
  $
    rm(i) k + (rm(i) q_(pm) q_(pm)^(ast)) / z = rm(i) (k + q_(0)^(2) / z) = rm(i) (k + q_(0)^(2) / (k + lambda)) = rm(i) (k^(2) + k lambda + q_(0)^(2)) / (k + lambda) = rm(i) (lambda^(2) + k lambda) / (k + lambda) = rm(i) lambda.
  $
  (12) 位置元素由 @ch5-eq-uniformization,
  $
    (rm(i)^(2) k q_(pm)) / z + q_(pm) = q_(pm) (1 - k / z) = q_(pm) lambda / z
  $
  (21), (22) 位置同理.
  $
    "RHS" = Y_(pm) (rm(i) lambda sigma_(3)) = mat(
      rm(i) lambda, (q_(pm) lambda) / z;
      (-q_(pm)^(ast) lambda) / z, -rm(i) lambda;
    )
  $
]

#remark[
  在处理非零边界的 RH 问题时, 如遇到矩阵等号左右不同, 立即考虑 $z, lambda, k, q_(0)$ 的关系, 以及 Joukowsky 变换.
]

将 @ch5-eq-Lax-diagonalization 带入 @ch5-eq-Lax-asymptotic
$
  (Y_(pm)^(-1) Phi)_(x) = rm(i) lambda sigma_(3) (Y_(pm)^(-1) Phi), quad (Y_(pm)^(-1) Phi)_(t) = -2 rm(i) k lambda sigma_(3) (Y_(pm)^(-1) Phi).
$ <ch5-eq-Lax-diagonal>
可得渐近谱问题 @ch5-eq-Lax-asymptotic 的解
$
  Phi = Y_(pm) E, quad theta(z) = lambda(z) x - 2 k(z) lambda(z) t.
$
为表示方便, 我们记 $E = rm(e)^(rm(i) theta(z) sigma_(3))$, $hat(E) = rm(e)^(rm(i) theta(z) hat(sigma)_(3))$, 因此 Lax 对 @ch5-eq-Lax-gauged 的 Jost 函数 $Phi_(pm)$ 可定义为满足如下边界条件的解
$
  Phi_(pm) ~ Y_(pm) E, quad x -> pm infinity.
$
于是对规范 Lax 对 @ch5-eq-Lax-gauged 做变换
$
  J_(pm)(x, t, z) = Phi_(pm)(x, t, z) E(x, t, z)^(-1),
$ <ch5-eq-Jost-definition>
则
$
  J_(pm) ~ Y_(pm), quad x -> pm infinity,
$ <ch5-eq-Jost-normalization>
并得到等价 Lax 对
$
  (Y_(pm)^(-1) J_(pm))_(x) + rm(i) lambda [Y_(pm)^(-1) J_(pm), sigma_(3)] = Y_(pm)^(-1) Delta Q_(pm) J_(pm),
$ <ch5-eq-Jost-Lax-x>
$
  (Y_(pm)^(-1) J_(pm))_(t) - 2 rm(i) k lambda [Y_(pm)^(-1) J_(pm), sigma_(3)] = Y_(pm)^(-1) Delta T_(pm) J_(pm),
$ <ch5-eq-Jost-Lax-t>
其中 $Delta Q_(pm) = Q - Q_(pm)$, $Delta T_(pm) = T - T_(pm)$.

#proof[
  首先注意到 $X = X_(pm) + Delta Q_(pm)$, 将 @ch5-eq-Jost-definition 带入 @ch5-eq-Lax-gauged 可得
  $
    (J_(pm) E)_(x) & = X (J_(pm) E) \
    J_(pm, x) E + J_(pm) E (rm(i) lambda sigma_(3)) & = (X_(pm) + Delta Q_(pm)) J_(pm) E \
    ==> J_(pm, x) + J_(pm) (rm(i) lambda sigma_(3)) & = (Y_(pm) (rm(i) lambda sigma_(3)) Y_(pm)^(-1) + Delta Q_(pm)) J_(pm) \
    ==> (Y_(pm)^(-1) J_(pm))_(x) + rm(i) lambda [Y_(pm)^(-1) J_(pm), sigma_(3)] & = Y_(pm)^(-1) Delta Q_(pm) J_(pm).
  $
]

上面两个式子可写为全微分形式
$
  rm(d)(hat(E)^(-1) Y_(pm)^(-1) J_(pm)) = hat(E)^(-1) Y_(pm)^(-1) (Delta Q_(pm) rm(d) x + Delta T_(pm) rm(d) t) Phi_(pm), quad Phi_(pm) = J_(pm) E.
$ <ch5-eq-Jost-total-differential>
对全微分形式 @ch5-eq-Jost-total-differential 沿特殊路径 $(-infinity, t) -> (x, t)$ 和 $(infinity, t) -> (x, t)$ 分别积分, 可得 Jost 函数的 Volterra 积分方程
$
  J_(-)(x, t, z) = Y_(-) + integral_(-infinity)^(x) Y_(-) rm(e)^(rm(i) lambda (x - y) hat(sigma)_(3)) Y_(-)^(-1) Delta Q_(-)(y, t) J_(-)(y, t, z) rm(d) y,
$ <ch5-eq-Volterra-minus>
$
  J_(+)(x, t, z) = Y_(+) - integral_(x)^(infinity) Y_(+) rm(e)^(rm(i) lambda (x - y) hat(sigma)_(3)) Y_(+)^(-1) Delta Q_(+)(y, t) J_(+)(y, t, z) rm(d) y.
$ <ch5-eq-Volterra-plus>

#proof[Volterra 积分的推导][
  令 $W = Y_(-)^(-1) J_(-)$, 则 @ch5-eq-Jost-Lax-x 给出
  $
    W_(x) + rm(i) lambda [W, sigma_(3)] = Y_(-)^(-1) Delta Q_(-) J_(-) = (Y_(-)^(-1) Delta Q_(-) Y_(-)) W.
  $
  记 $M = Y_(-)^(-1) Delta Q_(-) Y_(-)$. 满足 $W -> I$ ($x -> -infinity$) 的解为
  $
    W(x) = I + integral_(-infinity)^(x) rm(e)^(rm(i) lambda (x - y) hat(sigma)_(3)) M(y) W(y) rm(d) y,
  $
  其中 $rm(e)^(rm(i) phi hat(sigma)_(3)) A = rm(e)^(rm(i) phi sigma_(3)) A rm(e)^(-rm(i) phi sigma_(3))$. 左乘 $Y_(-)$ 并利用 $Y_(-) W = J_(-)$, 即得 @ch5-eq-Volterra-minus. 对 $J_(+)$ 的推导相同, 只是积分方向改为从 $+infinity$ 到 $x$, 故出现负号.

]

=== $J_(pm)$ 的依赖性

由于 $Phi_(pm) = J_(pm) E$ 满足 Lax 对 @ch5-eq-Lax-gauged, 且其解线性相关, 因此存在与 $x, t$ 无关的矩阵 $S(z)$ 使得
$
  Phi_(+) = Phi_(-) S(z) ==> J_(+) E = J_(-) E S(z) ==> J_(+) = J_(-) E S(z) E^(-1).
$ <ch5-eq-scattering-relation-phi>
即
$
  J_(+)(x, t, z) = J_(-)(x, t, z) hat(E) S(z).
$ <ch5-eq-scattering-Jost>
其中 $S(z) = (s_(i j)(z))$ 与 $x, t$ 无关, 称为散射矩阵.

=== $J_(pm)$ 和 $S(z)$ 的解析性

#theorem[
  设两侧分别满足 $q - q_(pm) in L^(1)(RR_(pm))$, 在 $z != 0, pm rm(i) q_(0)$ 的相应闭解析域上逐列考虑, 由 @ch5-eq-Volterra-minus 和 @ch5-eq-Volterra-plus 定义的特征函数 $J_(pm)$ 存在且唯一.
]

#proof[
  仅证明 $J_(-, 1)$, 对 Volterra 积分 @ch5-eq-Volterra-minus 左右两边同时乘以 $Y_(-)^(-1)$ 可得
  $
    Y_(-)^(-1) J_(-)(x, t, z) = I + integral_(-infinity)^(x) rm(e)^(rm(i) lambda(x - y) sigma_(3)) (Y_(-)^(-1) Delta Q_(-)(y, t) Y_(-)) (Y_(-)^(-1) J_(-)(y, t, z)) rm(e)^(-rm(i) lambda(x - y) sigma_(3)) rm(d) y.
  $ <ch5-eq-Volterra-minus-scaled>
  不妨记 $J_(pm) = (J_(pm, 1), J_(pm, 2))$, 令 $w(x, t, z) = Y_(-)^(-1) J_(-, 1)$, 可将 @ch5-eq-Volterra-minus-scaled 中 $J_(-, 1)$ 的积分方程写为
  $
    w(x, t, z) = mat(1; 0) + integral_(-infinity)^(x) F w(y, t, z) rm(d) y.
  $
  其中
  $
    F = F(x - y, z) = diag(1, rm(e)^(-2 rm(i) lambda (x - y))) Y_(-)^(-1) Delta Q_(-)(y, t) Y_(-).
  $ <ch5-eq-Volterra-kernel>
  记 $D_(-)^(epsilon) = (D^(-) without {0}) without (B_(epsilon)(rm(i) q_(0)) union B_(epsilon)(-rm(i) q_(0)))$, 其中 $B_(epsilon)(pm rm(i) q_(0)) = {z in CC : abs(z mp rm(i) q_(0)) < epsilon}$, 且 $0 < epsilon < 1$. 定义递推序列
  $
          w^(0) & = (1, 0)^(T), \
    w^((n + 1)) & = integral_(-infinity)^(x) F w^((n))(y, t, z) rm(d) y, quad n = 0, 1, 2, dots.c.
  $ <ch5-eq-Neumann-iteration>
  由此构建 Neumann 级数
  $
    w(x, t, z) = sum_(n = 0)^(infinity) w^((n))(x, t, z).
  $ <ch5-eq-Neumann-series>
  接下来只需证明 $w(x, t, z)$ 为方程 @ch5-eq-Volterra-minus 在 $D_(-)^(epsilon)$ 上的解. 仅需证明级数收敛且唯一即可.

  Step 1. $w(x, t, z)$的存在性

  定义向量的 $L^(1)$ 范数为 $norm(w) = abs(w_(1)) + abs(w_(2))$, 则
  $
    norm(w^((n + 1))) <= integral_(-infinity)^(x) norm(F) norm(w^((n))) rm(d) y,
  $ <ch5-eq-Volterra-estimate>
  直接计算可得如下估计
  $
    norm(F) <= norm(diag(1, rm(e)^(-2 rm(i) lambda (x - y)))) dot norm(Y_(-)^(-1)) dot norm(Delta Q_(-)(y, t)) dot norm(Y_(-)),
  $ <ch5-eq-estimate-kernel>
  $
    c_(epsilon) = sup_(z in D_(-)^(epsilon)) (1 + q_(0) / abs(z))^(2) / abs(1 + q_(0)^(2) / z^(2)) < infinity,
  $ <ch5-eq-estimate-ceps>
  $
    norm(diag(1, rm(e)^(-2 rm(i) lambda (x - y)))) <= 1 + rm(e)^(2 Im lambda (x - y)) <= 2,
  $ <ch5-eq-estimate-diagonal>
  $
    norm(Delta Q_(-)) <= 2 abs(q(x) - q_(-))
  $ <ch5-eq-estimate-potential>
  将上述估计带入 @ch5-eq-Volterra-estimate, 可得
  $
    norm(w^((n + 1))(x, t, z)) <= 4 c_(epsilon) integral_(-infinity)^(x) abs(q - q_(-)) dot norm(w^((n))(y, t, z)) rm(d) y.
  $ <ch5-eq-estimate-induction>
  不妨记
  $
    rho(x, t) = 4 c_(epsilon) integral_(-infinity)^(x) abs(q - q_(-)) rm(d) y,
  $
  则易得当 $q(x) - q_(-) in L^(1)(RR_(-))$ 时, 对于任意固定 $x$, $rho(x, t) < infinity$, 积分存在, 且
  $
    rho_(x)(x, t) = 4 c_(epsilon) abs(q - q_(-)), quad norm(w^((1))) <= rho(x, t),
  $
  由数学归纳法, 假设 $norm(w^((n))) <= rho^(n) / n!$, 则由 @ch5-eq-estimate-induction 可得
  $
    norm(w^((n + 1))) & <= 4 c_(epsilon) integral_(-infinity)^(x) abs(q - q_(-)) (rho^(n)(y, t)) / n! rm(d) y \
                      & = integral_(-infinity)^(x) rho_(x)(y, t) (rho^(n)(y, t)) / n! rm(d) y = rho^(n + 1) / (n + 1)!.
  $
  由此可得 @ch5-eq-Volterra-minus 的级数解积分收敛且有界, 另外由于 $w^((0)), F$ 对于 $z$ 的解析性, 递推可得 $w^((n)), n >= 1$ 时解析.

  由于 $q(x) - q_(-) in L^(1)(RR_(-))$, 则对 $x <= a in RR$ 及 $z in D_(-)^(epsilon)$, 有
  $
    rho(x, t) <= 4 c_(epsilon) integral_(-infinity)^(a) abs(q - q_(-)) rm(d) y = sigma < infinity,
  $
  其中 $sigma$ 为与 $x$ 无关的常数, 故
  $
    norm(w^((n))) <= sigma^(n) / n!,
  $
  故 @ch5-eq-Neumann-series 定义的 Neumann 级数在 $x in (-infinity, a)$ 上绝对一致收敛, 且在 $z in D_(-)^(epsilon)$ 内解析.
  利用 @ch5-eq-Neumann-iteration - @ch5-eq-Neumann-series, 有
  $
    w(x, t, z) & = w^((0)) + sum_(n = 1)^(infinity) w^((n)) \
    & = w^((0)) + sum_(n = 1)^(infinity) integral_(-infinity)^(x) F w^((n))(y, t, z) rm(d) y = w^((0)) + integral_(-infinity)^(x) F sum_(0)^(+infinity) w^((n))(y, t, z) rm(d) y \
    & = w^((0)) + integral_(-infinity)^(x) F w(y, t, z) rm(d) y,
  $
  故 @ch5-eq-Neumann-series 定义的 $w(x, t, z)$ 是方程 @ch5-eq-Volterra-minus 的解.

  Step 2. $w(x, t, z)$的唯一性:

  为证明唯一性, 不妨设 $tilde(w)(x, t, z)$ 也是方程 @ch5-eq-Volterra-minus 的解, 令 $h = tilde(w)(x, t, z) - w(x, t, z)$, 则
  $
    norm(h(x, t, z)) <= integral_(-infinity)^(x) norm(F) dot norm(h(y, t, z)) rm(d) y.
  $
  利用 @ch5-eq-estimate-kernel - @ch5-eq-estimate-potential 估计得
  $
    norm(h(x, t, z)) <= 4 c_(epsilon) integral_(-infinity)^(x) abs(q - q_(-)) dot norm(h(y, t, z)) rm(d) y = integral_(-infinity)^(x) rho_(x)(y, t) norm(h(y, t, z)) rm(d) y.
  $
  由 Gronwall 不等式可得 $h(x, t, z) = 0$, 从而证明了 $w(x, t, z)$ 的唯一性.
  // 因此, 级数 \eqref{ch5-eq-volterra-minus} 在 $D_-^epsilon$ 上收敛, 从而证明了 $w(x, t, z)$ 的存在性.
]

由 @ch5-eq-Volterra-kernel 可得 $J_(-, 1)$ 在 $D_(-)$ 上解析: 第一列的核为 $diag(1, rm(e)^(-2 rm(i) lambda(x - y))) Y_(-)^(-1) Delta Q_(-) Y_(-)$, 当 $x - y > 0$ 时要求 $Im lambda <= 0$. 对第二列, 相应的核为 $diag(rm(e)^(2 rm(i) lambda(x - y)), 1) Y_(-)^(-1) Delta Q_(-) Y_(-)$, 收敛要求 $Im lambda >= 0$, 故 $J_(-, 2)$ 在 $D_(+)$ 上解析. 对 $J_(+)$ 的积分方向相反, 两列的解析域互换, 即 $J_(+, 2)$ 在 $D_(-)$ 上解析, $J_(+, 1)$ 在 $D_(+)$ 上解析. 即
$
  J_(+) = mat(
    J_(+)^((1 1)), J_(+)^((1 2));
    J_(+)^((2 1)), J_(+)^((2 2));
  ) = (J_(+, 1), J_(+, 2)), quad
  J_(-) = mat(
    J_(-)^((1 1)), J_(-)^((1 2));
    J_(-)^((2 1)), J_(-)^((2 2));
  ) = (J_(-, 1), J_(-, 2)).
$
由 Lax 对 @ch5-eq-Lax-gauged 可得 $tr(X) = tr(T) = 0$, 由 Abel 定理可得
$
  det(Phi_(pm))_(x) = det(Phi_(pm))_(t) = 0 ==> det(Phi_(pm)) = C,
$
而由变换 @ch5-eq-Jost-definition 可得
$
  det(J_(pm)) = det(Phi_(pm) E^(-1)) = det(Phi_(pm)).
$
故 $det(J_(pm)) = c(z)$ 与 $x, t$ 无关, 再利用 @ch5-eq-Jost-normalization 有
$
  det(J_(pm)) = lim_(x -> pm infinity) det(J_(pm)) = det(Y_(pm)) = 1 + q_(0)^(2) / z^(2) = gamma != 0
$ <ch5-eq-Jost-determinant>
故 $J_(pm)$ 可逆, 计算可得
$
  J_(+)^(-1) & = 1 / gamma mat(J_(+)^((2 2)), -J_(+)^((1 2)); -J_(+)^((2 1)), J_(+)^((1 1))) = (hat(J)_(+)^(-), hat(J)_(+)^(+))^(T), \
  J_(-)^(-1) & = 1 / gamma mat(J_(-)^((2 2)), -J_(-)^((1 2)); -J_(-)^((2 1)), J_(-)^((1 1))) = (hat(J)_(-)^(+), hat(J)_(-)^(-))^(T).
$
这里 $hat(J)_(+)^(-)$ 与 $hat(J)_(-)^(-)$ 分别在 $D^(-)$ 解析, $hat(J)_(+)^(+)$ 与 $hat(J)_(-)^(+)$ 分别在 $D^(+)$ 解析: 例如 $J_(+)^(-1)$ 的第一行由 $J_(+, 2)$ 的元素组成, 第二行由 $J_(+, 1)$ 的元素组成; $J_(-)^(-1)$ 则相反. 这些行向量的解析域是后文判断 $s_(1 1), s_(2 2)$ 解析性的关键.
由 @ch5-eq-scattering-Jost, @ch5-eq-Jost-determinant 可得 $det S = 1$, 且
$
  hat(E) S(z) & = hat(E) mat(s_(1 1), s_(1 2); s_(2 1), s_(2 2)) \
  & = J_(-)^(-1) J_(+) = mat(gap: #0.5em, display(hat(J)_(-)^(+)); display(hat(J)_(-)^(-))) mat(J_(+, 1), J_(+, 2)) = mat(gap: #0.5em, display(hat(J)_(-)^(+)) J_(+, 1), display(hat(J)_(-)^(+)) J_(+, 2); display(hat(J)_(-)^(-)) J_(+, 1), display(hat(J)_(-)^(-)) J_(+, 2))
$
由此可见, $s_(1 1)(z)$ 在 $D^(+)$ 上解析, $s_(2 2)(z)$ 在 $D^(-)$ 上解析, $s_(1 2)(z), s_(2 1)(z)$ 连续到边界 $Sigma$.

#remark[
  这里也可以用另一种方法证明 $S(z)$ 的解析性, 将 @ch5-eq-scattering-Jost 展开得
  $
    J_(+, 1)(z) = s_(1 1)(z) J_(-, 1)(z) + s_(2 1)(z) rm(e)^(-2 rm(i) theta(z)) J_(-, 2)(z),
  $ <ch5-eq-scattering-column-1>
  $
    J_(+, 2)(z) = s_(1 2)(z) rm(e)^(2 rm(i) theta(z)) J_(-, 1)(z) + s_(2 2)(z) J_(-, 2)(z),
  $ <ch5-eq-scattering-column-2>
  则
  $
    s_(1 1)(z) = 1 / gamma det(J_(+, 1), J_(-, 2)), quad s_(2 1)(z) = 1 / gamma rm(e)^(2 rm(i) theta(z)) det(J_(-, 1), J_(+, 1)),
  $ <ch5-eq-scattering-s11-s21>
  $
    s_(1 2)(z) = 1 / gamma rm(e)^(-2 rm(i) theta(z)) det(J_(+, 2), J_(-, 2)), quad s_(2 2)(z) = 1 / gamma det(J_(-, 1), J_(+, 2)).
  $ <ch5-eq-scattering-s12-s22>
  由 $J_(pm)$ 各列的解析性可知, $s_(1 1)$ 在 $D^(+)$ 上解析, $s_(2 2)$ 在 $D^(-)$ 上解析, $s_(1 2), s_(2 1)$ 连续到边界.
]

=== $J_(pm)$ 和 $S(z)$ 的对称性

#theorem[
  $J_(pm)$ 和 $S(z)$ 具有如下对称性
  $
     J_(pm)(x, t, z) & = -sigma J_(pm)^(ast)(x, t, z^(ast)) sigma \
     J_(pm)(x, t, z) & = rm(i) / z J_(pm)(x, t, -q_(0)^(2) / z) sigma_(3) Q_(pm) \
    S^(ast)(z^(ast)) & = -sigma S(z) sigma \
                S(z) & = (sigma_(3) Q_(-))^(-1) S(-q_(0)^(2) / z) (sigma_(3) Q_(+))
  $
  其中 $sigma = rm(i) sigma_(2)$, $sigma_(3)$ 为 Pauli 矩阵.
]

#remark[
  这里用 $sigma = rm(i) sigma_(2)$ 而不是 $sigma_(2)$: $sigma$ 是实矩阵, 故 $sigma^(ast) = sigma$, 对称性 $J_(pm) = -sigma J_(pm)^(ast) sigma$ 中的系数全为实数, 形式更简洁; 若用 $sigma_(2)$, 则需额外处理 $sigma_(2)^(ast) = -sigma_(2)$ 带来的共轭.
]

上述对称性按照矩阵列展开为
$
  J_(pm, 1)(x, t, z) = sigma J_(pm, 2)^(ast)(x, t, z^(ast))
$ <ch5-eq-symmetry-Jost-1>
$
  J_(pm, 2)(x, t, z) = -sigma J_(pm, 1)^(ast)(x, t, z^(ast))
$ <ch5-eq-symmetry-Jost-2>
$
  J_(pm, 1)(x, t, z) = (rm(i) q_(pm)^(ast)) / z J_(pm, 2)(x, t, -q_(0)^(2) / z)
$ <ch5-eq-symmetry-Jost-3>
$
  J_(pm, 2)(x, t, z) = (rm(i) q_(pm)) / z J_(pm, 1)(x, t, -q_(0)^(2) / z)
$ <ch5-eq-symmetry-Jost-4>
$
  s_(1 1)(z) = s_(2 2)^(ast)(z^(ast)), quad s_(1 2)(z) = -s_(2 1)^(ast)(z^(ast)),
$ <ch5-eq-symmetry-scattering-1>
$
  s_(1 1)(z) = q_(-) / q_(+) s_(2 2)(-q_(0)^(2) / z), quad s_(1 2)(z) = q_(+) / q_(-)^(ast) s_(2 1)(-q_(0)^(2) / z),
$ <ch5-eq-symmetry-scattering-2>
$
  s_(2 1)(z) = q_(+)^(ast) / q_(-) s_(1 2)(-q_(0)^(2) / z), quad s_(2 2)(z) = q_(+) / q_(-) s_(1 1)(-q_(0)^(2) / z).
$ <ch5-eq-symmetry-scattering-3>
其中后两式由 $S(z) = B_(-)^(-1) S(-q_(0)^(2) / z) B_(+)$, $B_(pm) = sigma_(3) Q_(pm)$ 逐元素展开得到; 因 $abs(q_(pm)) = q_(0)$, 有 $q_(pm)^(ast) = q_(0)^(2) / q_(pm)$, 故这些系数也可写成 $q_(-) q_(+)^(ast) / q_(0)^(2)$ 等形式.

#proof[
  定义 $cal(C) A(z) = -sigma A(z^(ast))^(ast) sigma$, 因 $sigma^(2) = -I$, 此变换反序保持矩阵乘法: $cal(C)(A B) = cal(C)(B) dot cal(C)(A)$. 直接代入得到
  $
    cal(C) X = X, quad cal(C) T = T, quad cal(C) Y_(pm) = Y_(pm), quad cal(C) E = E.
  $ <ch5-eq-symmetry-invariance>
  例如对 $Phi_(x) = X Phi$ 逐项取共轭, 有
  $
    partial_(x) Phi(z^(ast))^(ast) = X(z^(ast))^(ast) Phi(z^(ast))^(ast).
  $ <ch5-eq-symmetry-ode-conjugate>
  左乘 $-sigma$, 右乘 $sigma$, 利用 $sigma^(2) = -I$, 得
  $
    partial_(x)(cal(C) Phi) = (cal(C) X)(cal(C) Phi) = X(cal(C) Phi).
  $ <ch5-eq-symmetry-ode-solution>
  时间方程同理. 端点条件给出
  $
    (cal(C) Phi_(pm)) E^(-1) -> (cal(C) Y_(pm)) = Y_(pm), quad x -> plus.minus infinity.
  $ <ch5-eq-symmetry-asymptotic>
  逐列应用 Volterra 唯一性可得
  $
    J_(pm)(z) = -sigma J_(pm)(z^(ast))^(ast) sigma.
  $ <ch5-eq-symmetry-Jost>
  实连续谱及圆上的正则点由 $S = Phi_(-)^(-1) Phi_(+)$ 得 $cal(C) S = S$. 对于换叶对称性, 记 $w = -q_(0)^(2) / z$, $B_(pm) = sigma_(3) Q_(pm)$. 由于 $B_(pm)^(2) = q_(0)^(2) I$ 且 $Y_(pm)$ 与 $B_(pm)$ 可交换, 有
  $
    Y_(pm)(z) = (rm(i) / z) B_(pm) Y_(pm)(w) = Y_(pm)(w)(rm(i) / z) B_(pm), quad E(w) B_(pm) = B_(pm) E(z).
  $
  又 $k(w) = k(z)$, $lambda(w) = -lambda(z)$, 故 $Phi_(pm)(w) rm(i) B_(pm) / z$ 满足 $z$ 处的 Lax 对和边界条件. 用唯一性和散射关系得到
  $
    Phi_(pm)(z) = Phi_(pm)(w) rm(i) B_(pm) / z, quad S(z) = B_(-)^(-1) S(w) B_(+).
  $

]

=== $J_(pm)$ 和 $S(z)$ 的渐近性

由 Lax 对 @ch5-eq-Lax 及渐近替换 $Phi = J E$ 出发, 易见
$
  J_(pm) = I + (D_(pm) + rm(i) sigma_(3) Q) / z + cal(O)(z^(-2)), quad z -> infinity.
$ <ch5-eq-Jost-z-infinity>
$
  J_(pm) = rm(i) / z sigma_(3) Q_(pm) + cal(O)(1), quad z -> 0.
$ <ch5-eq-Jost-z-zero>
更进一步可得
$
  S(z) = I + cal(O)(z^(-1)), quad z -> infinity, quad S(z) = diag(q_(-) / q_(+), q_(+) / q_(-)) + cal(O)(z), quad z -> 0.
$ <ch5-eq-scattering-asymptotic>
$z -> 0$ 时的极限可由换叶关系 @ch5-eq-symmetry-scattering-2 与 $S(w) -> I$ ($w = -q_(0)^(2) / z -> infinity$) 得到: $s_(1 1)(z) -> (q_(-) / q_(+)) s_(2 2)(w) -> q_(-) / q_(+)$, $s_(2 2)(z) -> (q_(+) / q_(-)) s_(1 1)(w) -> q_(+) / q_(-)$, 而非对角元趋于零.

#proof[这里书上证明过于繁琐, 我给出一个更简洁地证明][
  仅证明 $z -> infinity$ 时的渐近行为, 考虑空间部分的 Lax 方程. 将 $Phi = J_(pm) E$ 代入 $Phi_(x) = (rm(i) k sigma_(3) + Q) Phi$, 两边右乘 $E^(-1)$
  $
    J_(pm, x) - rm(i) k sigma_(3) J_(pm) + rm(i) lambda J_(pm) sigma_(3) = Q J_(pm).
  $ <ch5-eq-Jost-ode>

  由单值化参数定义 $z = k + lambda$ 及 $lambda^(2) = k^(2) + q_(0)^(2)$ 可知, 当 $z -> infinity$ 时:
  $
    lambda = z / 2 + q_(0)^(2) / (2 z), quad k = z / 2 - q_(0)^(2) / (2 z).
  $
  $J_(pm)$ 在 $z -> infinity$ 处的渐近展开为:
  $
    J_(pm) = J_(0)^(pm) + J_(1)^(pm) / z + cal(O)(z^(-2)).
  $ <ch5-eq-Jost-expansion>
  将展开式带入方程 @ch5-eq-Jost-ode 中, 并按 $z$ 的幂次收集各项:
  $
    (J_(0, x)^(pm) + J_(1, x)^(pm) / z) - rm(i) (z / 2 - q_(0)^(2) / (2 z)) sigma_(3) (J_(0)^(pm) + J_(1)^(pm) / z) + rm(i) (z / 2 + q_(0)^(2) / (2 z)) (J_(0)^(pm) + J_(1)^(pm) / z) sigma_(3) = Q (J_(0)^(pm) + J_(1)^(pm) / z).
  $
  比较等式两端 $z$ 的各次幂系数:
  $
    z^(1) : quad rm(i) / 2 [J_(0)^(pm), sigma_(3)] = 0,
  $ <ch5-eq-expansion-z1>
  $
    z^(0) : quad J_(0, x)^(pm) + rm(i) / 2 [J_(1)^(pm), sigma_(3)] = Q J_(0)^(pm).
  $ <ch5-eq-expansion-z0>

  由 @ch5-eq-expansion-z1 可知, $J_(0)^(pm)$ 为对角矩阵, 故其 $J_(0, x)^(pm)$ 也是对角阵. 又由于 $[J_(1)^(pm), sigma_(3)]$ 的对角线元素为 $0$, 同时位势矩阵 $Q$ 纯为非对角阵, 故 $Q J_(0)^(pm)$ 也只有非对角元素. 分离 @ch5-eq-expansion-z0 的对角部分与非对角部分
  $
    J_(0, x)^(pm) = 0, quad rm(i) / 2 [J_(1)^(pm), sigma_(3)] = Q J_(0)^(pm).
  $ <ch5-eq-expansion-separation>
  又 $Y_(pm)(z) -> I$ ($z -> infinity$), 由 Volterra 归一化确定对角首项, 且 $J_(0, x)^(pm) = 0$, 故在全空间恒有 $J_(0)^(pm) = I$, 代入 @ch5-eq-expansion-separation, 得:
  $
    rm(i) / 2 [J_(1)^(pm), sigma_(3)] = Q.
  $
  令 $D_(pm)$ 为 $J_(1)^(pm)$ 的对角部分, $F_(pm)$ 为非对角部分. 由 $[J_(1)^(pm), sigma_(3)] = 2 F_(pm) sigma_(3)$ 得
  $
    F_(pm) = rm(i) sigma_(3) Q, quad (D_(pm))_(x) = rm(i) (abs(q)^(2) - q_(0)^(2)) sigma_(3).
  $
  第二式来自 $z^(-1)$ 项的对角部分, $D_(pm)$ 在各自归一化端取零. 将 $F_(pm) = rm(i) sigma_(3) Q$ 写成分量即 $(J_(1)^(pm))_(1 2) = rm(i) q$, $(J_(1)^(pm))_(2 1) = rm(i) q^(ast)$, 因此重构场只需比较非对角元:


  $
    q(x, t) = -rm(i) (J_(1)^(pm))_(1 2) = -rm(i) lim_(z -> infinity) z (J_(pm))_(1 2).
  $
]

#remark[
  跨章记号提醒: 第 2 章的空间 Lax 对为 $psi_(x) = -rm(i) zeta sigma_(3) psi + P psi$, 本章为 $Phi_(x) = rm(i) k sigma_(3) Phi + Q Phi$; 且本章的 $z = k + lambda$ 在 $z -> infinity$ 时满足 $z = 2 k + O(k^(-1))$. 因此本章的 $1 / z$ 展开系数与第 2 章的 $1 / zeta$ 展开系数相差一个常数因子 (零背景极限下 $zeta = -k$, 对应因子 $-1 / 2$), 两章的重构公式 $q = -rm(i) (J_(1))_(1 2)$ 与 $q = 2 rm(i) (J^((1)))_(1 2)$ 并不矛盾. 对照阅读时不要直接把两式的系数互换.
]

== 相关广义 RH 问题

由 @ch5-eq-scattering-column-1 和 @ch5-eq-scattering-column-2 可定义在 $D^(pm)$ 内除离散极点外解析的矩阵
$
  M^(+) = (J_(+, 1) / s_(1 1), J_(-, 2)), quad M^(-) = (J_(-, 1), J_(+, 2) / s_(2 2)).
$
易见 $M^(pm)$ 分别在 $D^(pm)$ 上解析, 利用 Jost 函数和散射系数的渐近性, 容易证明
$
  M^(pm) = I + O(z^(-1)), quad z -> infinity, quad M^(pm) = rm(i) / z sigma_(3) Q_(-) + O(1), quad z -> 0.
$
其中 $z -> 0$ 的极限来自 $J_(+, 1)(z) ~ (rm(i) q_(+)^(ast) / z)(0, 1)^(T)$, $J_(-, 2)(z) ~ (rm(i) q_(-) / z, 0)^(T)$, 以及 $s_(1 1)(0) = q_(-) / q_(+)$, $s_(2 2)(0) = q_(+) / q_(-)$; 于是 $M^(+)$ 的两列分别趋于 $(0, rm(i) q_(-)^(ast) / z)^(T)$ 与 $(rm(i) q_(-) / z, 0)^(T)$, 合起来正是 $(rm(i) / z) sigma_(3) Q_(-)$. 同理可得 $M^(-)$ 的同一极限.
由此我们可得到下面广义 RH 问题

#theorem[
  $M^(pm)(x, t, z)$ 在 $CC without Sigma$ 上亚纯, 在 $s_(1 1)$ 于 $D^(+)$ 的零点与 $s_(2 2)$ 于 $D^(-)$ 的零点处满足留数条件, 且满足如下跳跃条件
  $
    M^(-)(x, t, z) = M^(+)(x, t, z) (I - G(x, t, z)), z in Sigma
  $ <ch5-eq-RHP-jump>
  $
    M^(pm) & = I + O(z^(-1)), z -> infinity \
    M^(pm) & = rm(i) / z sigma_(3) Q_(-) + O(1), z -> 0
  $
  其中跳跃矩阵为
  $
    G(x, t, z) = hat(E) mat(0, -tilde(rho)(z); rho(z), rho(z) tilde(rho)(z)),
  $
  这里反射系数为 $rho(z) = s_(2 1) / s_(1 1), tilde(rho)(z) = s_(1 2) / s_(2 2)$, 则 NLS 方程解可表示为
  $
    q(x, t) = -rm(i) lim_(z -> infinity) (z M^(+))_(1 2).
  $
]

#proof[跳跃矩阵 $G(x, t, z)$ 的推导][
  由分片解析矩阵 $M^(pm)$ 的定义可知, 它们的列向量分别为:
  $
    M_(1)^(+) = J_(+, 1) / s_(1 1), quad M_(2)^(+) = J_(-, 2), quad M_(1)^(-) = J_(-, 1), quad M_(2)^(-) = J_(+, 2) / s_(2 2).
  $
  则有
  $
    M_(1)^(+) = M_(1)^(-) + rho rm(e)^(-2 rm(i) theta) M_(2)^(+), quad M_(2)^(-) = tilde(rho) rm(e)^(2 rm(i) theta) M_(1)^(-) + M_(2)^(+)
  $ <ch5-eq-RHP-jump-system>
  将散射关系 @ch5-eq-scattering-column-1 - @ch5-eq-scattering-column-2 两边分别同除 $s_(1 1), s_(2 2)$, 并利用反射系数的定义得:
  $
    J_(+, 1) / s_(1 1) = J_(-, 1) + s_(2 1) / s_(1 1) rm(e)^(-2 rm(i) theta) J_(-, 2) ==> M_(1)^(+) = M_(1)^(-) + rho rm(e)^(-2 rm(i) theta) M_(2)^(+).
  $
  $
    J_(+, 2) / s_(2 2) = s_(1 2) / s_(2 2) rm(e)^(2 rm(i) theta) J_(-, 1) + J_(-, 2) ==> M_(2)^(-) = tilde(rho) rm(e)^(2 rm(i) theta) M_(1)^(-) + M_(2)^(+).
  $ <ch5-eq-RHP-jump-column-2>
  将 @ch5-eq-RHP-jump-system 代入 @ch5-eq-RHP-jump-column-2 中, 以消去 $M_(1)^(-)$:
  $
    M_(2)^(-) & = tilde(rho) rm(e)^(2 rm(i) theta) (M_(1)^(+) - rho rm(e)^(-2 rm(i) theta) M_(2)^(+)) + M_(2)^(+) = tilde(rho) rm(e)^(2 rm(i) theta) M_(1)^(+) - rho tilde(rho) M_(2)^(+) + M_(2)^(+) \
    & = tilde(rho) rm(e)^(2 rm(i) theta) M_(1)^(+) + (1 - rho tilde(rho)) M_(2)^(+).
  $ <ch5-eq-RHP-jump-reduced>
  联立 @ch5-eq-RHP-jump-system 和 @ch5-eq-RHP-jump-reduced:
  $
    M^(-) = (M_(1)^(-), M_(2)^(-)) = (M_(1)^(+), M_(2)^(+)) mat(
      1, tilde(rho) rm(e)^(2 rm(i) theta);
      -rho rm(e)^(-2 rm(i) theta), 1 - rho tilde(rho);
    ).
  $
  则
  $
    G(x, t, z) = mat(rm(e)^(rm(i) theta), 0; 0, rm(e)^(-rm(i) theta))
    mat(0, -tilde(rho)(z); rho(z), rho(z) tilde(rho)(z))
    mat(rm(e)^(-rm(i) theta), 0; 0, rm(e)^(rm(i) theta))
    = hat(E) mat(0, -tilde(rho)(z); rho(z), rho(z) tilde(rho)(z)).
  $
]

== 离散谱和留数条件

假设 $z_(n), (n = 1, 2, dots.c, N)$ 是 $s_(1 1)(z)$ 在 $D^(+)$ 中圆外上半平面的零点, 每个四元组取一个代表点; 则由对称性 @ch5-eq-symmetry-scattering-1 - @ch5-eq-symmetry-scattering-3 可得
$
  s_(1 1)(z_(n)) = 0 <==> s_(2 2)(z_(n)^(ast)) = 0 <==> s_(2 2)(-q_(0)^(2) / z_(n)) = 0 <==> s_(1 1)(-q_(0)^(2) / z_(n)^(ast)) = 0.
$
因此每个 $z_(n)$ 生成一个四元组
$
  {z_(n), z_(n)^(ast), -q_(0)^(2) / z_(n), -q_(0)^(2) / z_(n)^(ast)}.
$
其中 $z_(n)$ 与 $-q_(0)^(2) / z_(n)^(ast)$ 是 $s_(1 1)$ 在 $D^(+)$ 的零点, $z_(n)^(ast)$ 与 $-q_(0)^(2) / z_(n)$ 是 $s_(2 2)$ 在 $D^(-)$ 的零点. 对 $n = 1, dots.c, N$ 重新编号
$
  xi_(n) = z_(n), quad xi_(n + N) = -q_(0)^(2) / z_(n)^(ast), quad n = 1, dots.c, N,
$
则 $xi_(1), dots.c, xi_(2 N)$ 恰为 $s_(1 1)$ 在 $D^(+)$ 的全部零点, 而 $Z = {xi_(n), xi_(n)^(ast): n = 1, dots.c, 2 N}$ 为全部 $4 N$ 个离散谱点. 一般位置下这 $4 N$ 个点互不相同; 若出现重合, 需按高阶零点另行处理, 本章假定零点简单且不同. 第 $n$ 组取 $z_(n)$ 为 $D^(+)$ 中圆外上半平面的代表点, 复共轭把它映到圆外下半平面, 换叶 $z |-> -q_(0)^(2) / z$ 把它映到圆内上半平面, 复合 $z |-> -q_(0)^(2) / z^(ast)$ 给出圆内下半平面点. 换叶前后 $k$ 相同而 $lambda$ 变号, 其分布与映射关系见 @ch5-fig-discrete-spectrum.

#figure(
  ch5-discrete-spectrum(),
  caption: [两张谱叶沿 $C_(0)$ 粘合、连续谱定向 ($D^(+)$ 恒在左侧) 及一个一般四元组 ${z_(n), z_(n)^(ast), -q_(0)^(2) / z_(n), -q_(0)^(2) / z_(n)^(ast)}$ 的分布. 实心方块为 $s_(1 1)$ 的 $D^(+)$ 零点, 空心方块为 $s_(2 2)$ 的 $D^(-)$ 零点.],
) <ch5-fig-discrete-spectrum>

接下来我们考虑留数关系. 首先, 对 $z = xi_(n)$, 由 $s_(1 1)(xi_(n)) = 0$, 以及散射关系 @ch5-eq-scattering-s11-s21 推知 $J_(+, 1)(xi_(n))$ 与 $J_(-, 2)(xi_(n))$ 线性相关, 提取出震荡因子后记为:
$
  J_(+, 1)(xi_(n)) = b_(n) rm(e)^(-2 rm(i) theta(xi_(n))) J_(-, 2)(xi_(n)), quad n = 1, 2, dots.c, 2 N,
$ <ch5-eq-residue-kernel-pair>
其中 $b_(n)$ 为与 $x, t$ 无关的常数. 由此可计算 $J_(+, 1) / s_(1 1)$ 在此简单极点处的留数:
$
  limits(Res)_(z = xi_(n)) (J_(+, 1)(z)) / (s_(1 1)(z)) = (J_(+, 1)(xi_(n))) / (s'_(1 1)(xi_(n))) = C_(n) rm(e)^(-2 rm(i) theta(xi_(n))) J_(-, 2)(xi_(n)), quad C_(n) = b_(n) / (s'_(1 1)(xi_(n))).
$ <ch5-eq-residue-plus>
同理, 对 $z = xi_(n)^(ast)$, 由 $s_(2 2)(xi_(n)^(ast)) = 0$, 以及散射关系 @ch5-eq-scattering-s12-s22 可得:
$
  J_(+, 2)(xi_(n)^(ast)) = d_(n) rm(e)^(2 rm(i) theta(xi_(n)^(ast))) J_(-, 1)(xi_(n)^(ast)), quad n = 1, 2, dots.c, 2 N,
$
其中 $d_(n)$ 为与 $x, t$ 无关但 $b_(n)$ 有关的常数. 对上式两边同时取复共轭, 并在左乘 $sigma$ 可得:
$
  sigma J_(+, 2)^(ast)(xi_(n)^(ast)) = d_(n)^(ast) rm(e)^(-2 rm(i) theta^(ast)(xi_(n)^(ast))) sigma J_(-, 1)^(ast)(xi_(n)^(ast)).
$
利用对称性 @ch5-eq-symmetry-Jost-1 和 @ch5-eq-symmetry-Jost-2, 且注意到 $theta^(ast)(z^(ast)) = theta(z)$, 上式可化为:
$
  J_(+, 1)(xi_(n)) = -d_(n)^(ast) rm(e)^(-2 rm(i) theta(xi_(n))) J_(-, 2)(xi_(n)).
$
将其与 @ch5-eq-residue-kernel-pair 比较, 可得: $d_(n)^(ast) = -b_(n)$. 由此计算 $J_(+, 2) / s_(2 2)$ 在 $xi_(n)^(ast)$ 处的留数:
$
  limits(Res)_(z = xi_(n)^(ast)) (J_(+, 2)(z)) / (s_(2 2)(z)) = (J_(+, 2)(xi_(n)^(ast))) / (s'_(2 2)(xi_(n)^(ast))) = D_(n) rm(e)^(2 rm(i) theta(xi_(n)^(ast))) J_(-, 1)(xi_(n)^(ast)), quad D_(n) = d_(n) / (s'_(2 2)(xi_(n)^(ast))).
$ <ch5-eq-residue-minus>
利用散射系数的对称性 @ch5-eq-symmetry-scattering-1 有
$
  D_(n)^(ast) = (d_(n) / (s'_(2 2)(xi_(n)^(ast))))^(ast) = (d_(n)^(ast)) / ((s'_(2 2)(xi_(n)^(ast)))^(ast)) = (-b_(n)) / (s'_(1 1)(xi_(n))) = -C_(n) ==> D_(n) = -C_(n)^(ast).
$
同一四元组内的留数常数也相关. 记 $w = xi_(n + N) = -q_(0)^(2) / z_(n)^(ast)$. 由换叶关系 $s_(1 1)(z) = (q_(-) / q_(+)) s_(2 2)(-q_(0)^(2) / z)$ 在 $z = w$ 处求导, 注意
$
  rm(d) / (rm(d) z)(-q_(0)^(2) / z)|_(z = w) = q_(0)^(2) / w^(2) = -z_(n)^(ast) / w,
$
得
$
  s'_(1 1)(w) = q_(-) / q_(+) s'_(2 2)(z_(n)^(ast)) (-z_(n)^(ast) / w).
$
又由列对称性 @ch5-eq-symmetry-Jost-3 - @ch5-eq-symmetry-Jost-4,
$
  J_(+, 1)(w) = (rm(i) q_(+)^(ast) / w) J_(+, 2)(z_(n)^(ast)), quad J_(-, 1)(z_(n)^(ast)) = (rm(i) q_(-)^(ast) / z_(n)^(ast)) J_(-, 2)(w).
$
将这两式代入 $Res_(z = w)(J_(+, 1) / s_(1 1))$, 并用 $d_(n)^(ast) = -b_(n)$, $D_(n) = -C_(n)^(ast)$ 消去 $(J_(+, 2)(z_(n)^(ast))) / (s'_(2 2)(z_(n)^(ast))) = D_(n) rm(e)^(2 rm(i) theta(z_(n)^(ast))) J_(-, 1)(z_(n)^(ast))$, 得
$
  C_(n + N) = -(w^(2) C_(n)^(ast)) / q_(-)^(2).
$
故每个四元组只需独立指定一个范数常数 $C_(n)$.

联立 @ch5-eq-residue-plus 和 @ch5-eq-residue-minus 及 $D_(n) = -C_(n)^(ast)$, 可得分片解析矩阵 $M^(pm)$ 的留数条件 (注意留数应为 $2 times 2$ 矩阵, 只有相应的一列非零):
$
        limits(Res)_(z = xi_(n)) M^(+) & = mat(
                                           C_(n) rm(e)^(-2 rm(i) theta(xi_(n))) (J_(-, 2)(xi_(n)))_(1), 0;
                                           C_(n) rm(e)^(-2 rm(i) theta(xi_(n))) (J_(-, 2)(xi_(n)))_(2), 0;
                                         ), \
  limits(Res)_(z = xi_(n)^(ast)) M^(-) & = mat(
                                           0, -C_(n)^(ast) rm(e)^(2 rm(i) theta(xi_(n)^(ast))) (J_(-, 1)(xi_(n)^(ast)))_(1);
                                           0, -C_(n)^(ast) rm(e)^(2 rm(i) theta(xi_(n)^(ast))) (J_(-, 1)(xi_(n)^(ast)))_(2);
                                         ).
$

== RH 问题的可解性

=== 重构公式

为利用 Plemelj 公式求解 RH 问题, 我们需要去除 $M$ 的奇性, 将原来的 RH 问题转化为规范 RH 问题, 将 @ch5-eq-RHP-jump 改写为
$
  & M^(-) - I - rm(i) / z sigma_(3) Q_(-) - sum_(n = 1)^(2 N) (limits(Res)_(z = xi_(n)^(ast)) M^(-)) / (z - xi_(n)^(ast)) - sum_(n = 1)^(2 N) (limits(Res)_(z = xi_(n)) M^(+)) / (z - xi_(n)) \
  = & M^(+) - I - rm(i) / z sigma_(3) Q_(-) - sum_(n = 1)^(2 N) (limits(Res)_(z = xi_(n)^(ast)) M^(-)) / (z - xi_(n)^(ast)) - sum_(n = 1)^(2 N) (limits(Res)_(z = xi_(n)) M^(+)) / (z - xi_(n)) - M^(+) G.
$ <ch5-eq-Plemelj-regularization>
上述方程左边前四项在 $D^(-)$ 上解析, 且第五项极点为 $z = xi in D^(+)$, 因此在 $D^(-)$ 上解析. 于是 @ch5-eq-Plemelj-regularization 左边在 $D^(-)$ 上解析且渐近于 $O(1 / z), (z -> infinity)$. 同理 @ch5-eq-Plemelj-regularization 右边的正则化部分 $D^(+)$ 上解析, 且 $O(1 / z), (z -> infinity)$. 于是由 Plemelj 公式可得
$
  M(x, t, z) = I + rm(i) / z sigma_(3) Q_(-) + sum_(n = 1)^(2 N) (limits(Res)_(z = xi_(n)^(ast)) M^(-)) / (z - xi_(n)^(ast)) + sum_(n = 1)^(2 N) (limits(Res)_(z = xi_(n)) M^(+)) / (z - xi_(n)) + 1 / (2 pi rm(i)) integral_(Sigma) (M^(+)(s) G(x, t, s)) / (s - z) rm(d) s. quad z in CC without Sigma
$ <ch5-eq-Plemelj-solution>

#remark[
  这里是因为若记 @ch5-eq-Plemelj-regularization 的左边为 $F^(-)$, 右边为 $F^(+) - M^(+) G$, 则
  $
    F^(+)(z) - F^(-)(z) = M^(+) G, quad lim_(z -> infinity) F^(pm) = 0
  $
  满足标准 Plemelj 公式.
]

分别在 $D^(+)$ 和 $D^(-)$ 上考虑 @ch5-eq-Plemelj-solution 的第二, 第一列:

函数在点 $z = xi_(n) in D^(+)$ 上, 考虑 $M^(+)$ 的第二列 $J_(-, 2)$ (其第一分量即 $12$ 元), 有
$
  J_(-, 2)(xi_(n)) = mat((rm(i) q_(-)) / xi_(n); 1) - sum_(k = 1)^(2 N) (C_(k)^(ast) rm(e)^(2 rm(i) theta(xi_(k)^(ast))) J_(-, 1)(xi_(k)^(ast))) / (xi_(n) - xi_(k)^(ast)) + 1 / (2 pi rm(i)) integral_(Sigma) ((M^(+) G)_(2)) / (s - xi_(n)) rm(d) s, quad n = 1, 2, dots.c, 2 N.
$ <ch5-eq-singular-equation-12>
函数在点 $z = xi_(n)^(ast) in D^(-)$ 上, 考虑 $M^(-)$ 的第一列 $J_(-, 1)$ (其第二分量即 $21$ 元), 有
$
  J_(-, 1)(xi_(n)^(ast)) = mat(1; (rm(i) q_(-)^(ast)) / xi_(n)^(ast)) + sum_(k = 1)^(2 N) (C_(k) rm(e)^(-2 rm(i) theta(xi_(k))) J_(-, 2)(xi_(k))) / (xi_(n)^(ast) - xi_(k)) + 1 / (2 pi rm(i)) integral_(Sigma) ((M^(+) G)_(1)) / (s - xi_(n)^(ast)) rm(d) s, quad n = 1, 2, dots.c, 2 N.
$ <ch5-eq-singular-equation-21>
故 $z -> infinity$ 时, @ch5-eq-Plemelj-solution 的渐近展开为
$
  M(x, t, z) = I + 1 / z { rm(i) sigma_(3) Q_(-) + sum_(n = 1)^(2 N) (limits(Res)_(xi_(n)) M^(+) + limits(Res)_(xi_(n)^(ast)) M^(-)) - 1 / (2 pi rm(i)) integral_(Sigma) M^(+)(s) G(s) rm(d) s } + O(z^(-2)).
$ <ch5-eq-Plemelj-asymptotic>
取 $M = M^(+)$, 比较矩阵 @ch5-eq-Plemelj-asymptotic 和 @ch5-eq-Jost-z-infinity 的 12 位置元素, 可得 NLS 方程位势函数和 RH 问题解相联系的重构公式
$
  q(x, t) = -rm(i) lim_(z -> infinity) z (M^(+))_(1 2) = q_(-) + rm(i) sum_(n = 1)^(2 N) C_(n)^(ast) rm(e)^(2 rm(i) theta(xi_(n)^(ast))) (J_(-, 1)(xi_(n)^(ast)))_(1) + 1 / (2 pi) integral_(Sigma) (M^(+)(s) G(s))_(1 2) rm(d) s.
$
这里把符号来源写全: 由 @ch5-eq-Plemelj-asymptotic 与 @ch5-eq-Jost-z-infinity,
$
  z(M^(+))_(1 2) -> rm(i) q_(-) + sum_(n = 1)^(2 N) limits(Res)_(z = xi_(n)^(ast)) (M^(-))_(1 2) - 1 / (2 pi rm(i)) integral_(Sigma) (M^(+) G)_(1 2) rm(d) s,
$
而由 @ch5-eq-residue-minus 的矩阵形式, $Res_(z = xi_(n)^(ast))(M^(-))_(1 2) = -C_(n)^(ast) rm(e)^(2 rm(i) theta(xi_(n)^(ast))) (J_(-, 1)(xi_(n)^(ast)))_(1)$; 左乘 $-rm(i)$ 后两个负号相消, 故留数项系数为 $+rm(i)$. 这与 $z -> infinity$ 时 $J_(pm) = I + (rm(i) sigma_(3) Q + D_(pm)) / z + O(z^(-2))$、$(J_(1))_(1 2) = rm(i) q$ 的约定一致.

=== 迹公式和相位差条件

由前面知道 $s_(1 1)$ 和 $s_(2 2)$ 分别在 $D^(+)$ 和 $D^(-)$ 上解析, 其离散零点分别为 ${xi_(n)}$ 和 ${xi_(n)^(ast)}$, 则
$
  beta^(+) = s_(1 1)(z) prod_(j = 1)^(2 N) (z - xi_(j)^(ast)) / (z - xi_(j)), quad beta^(-) = s_(2 2)(z) prod_(j = 1)^(2 N) (z - xi_(j)) / (z - xi_(j)^(ast)).
$ <ch5-eq-beta-function>
仍在 $D^(+)$ 和 $D^(-)$ 上分别解析, 但不再有零点, 且 $beta^(+) beta^(-) = s_(1 1) s_(2 2) (z in Sigma)$. 由
$
  det S(z) = s_(1 1)(z) s_(2 2)(z) - s_(1 2)(z) s_(2 1)(z) = 1 ==> 1 / (s_(1 1)(z) s_(2 2)(z)) = 1 - rho(z) tilde(rho)(z) = 1 + rho(z) rho^(ast)(z^(ast)),
$
这里用了 $tilde(rho)(z) = -rho^(ast)(z^(ast))$, 它由 @ch5-eq-symmetry-scattering-1 直接得到. 则
$
  beta^(+) beta^(-) = s_(1 1) s_(2 2) = 1 / (1 + rho(z) rho^(ast)(z^(ast))) ==> ln beta^(+) + ln beta^(-) = -ln(1 + rho(z) rho^(ast)(z^(ast))), quad z in Sigma.
$ <ch5-eq-beta-jump>
由 Plemelj 公式可得
$
  ln beta^(pm)(z) = mp 1 / (2 pi rm(i)) integral_(Sigma) (ln(1 + rho(s) rho^(ast)(s^(ast)))) / (s - z) rm(d) s, quad z in D^(pm).
$ <ch5-eq-beta-Plemelj>
将上式带入 @ch5-eq-beta-function 可得迹公式
$
  s_(1 1)(z) = exp[-1 / (2 pi rm(i)) integral_(Sigma) (ln(1 + rho(s) rho^(ast)(s^(ast)))) / (s - z) rm(d) s] prod_(j = 1)^(2 N) (z - xi_(j)) / (z - xi_(j)^(ast)), quad z in D^(+),
$ <ch5-eq-trace-formula-s11>
$
  s_(2 2)(z) = exp[1 / (2 pi rm(i)) integral_(Sigma) (ln(1 + rho(s) rho^(ast)(s^(ast)))) / (s - z) rm(d) s] prod_(j = 1)^(2 N) (z - xi_(j)^(ast)) / (z - xi_(j)), quad z in D^(-).
$ <ch5-eq-trace-formula-s22>
特别的, 无反射情形下, $s_(1 2) = s_(2 1) = 0$, 则上述迹公式可简化为
$
  s_(1 1) = prod_(j = 1)^(2 N) (z - xi_(j)) / (z - xi_(j)^(ast)), quad z in D^(+); quad s_(2 2) = prod_(j = 1)^(2 N) (z - xi_(j)^(ast)) / (z - xi_(j)), quad z in D^(-).
$
令 $z -> 0$ (沿 $D^(+)$ 内路径) 则 @ch5-eq-trace-formula-s11 化为 (此时 $s_(1 1) = q_(-) / q_(+)$, 见 @ch5-eq-scattering-asymptotic)
$
  q_(-) / q_(+) = exp[rm(i) / (2 pi) integral_(Sigma) (ln(1 + rho(s) rho^(ast)(s^(ast)))) / s rm(d) s] prod_(j = 1)^(2 N) (xi_(j)) / (xi_(j)^(ast)).
$
对第 $n$ 个四元组, 两个 $D^(+)$ 零点为 $xi_(n) = z_(n)$ 与 $xi_(n + N) = -q_(0)^(2) / z_(n)^(ast)$, 它们的共轭分别为 $z_(n)^(ast)$ 与 $-q_(0)^(2) / z_(n)$, 于是
$
  (xi_(n)) / (xi_(n)^(ast)) dot (xi_(n + N)) / (xi_(n + N)^(ast)) = (z_(n)) / (z_(n)^(ast)) dot (-q_(0)^(2) / z_(n)^(ast)) / (-q_(0)^(2) / z_(n)) = rm(e)^(2 rm(i) arg z_(n)) rm(e)^(2 rm(i) arg z_(n)) = rm(e)^(4 rm(i) arg z_(n)).
$
注意因子 $4$ 来自每个四元组的两个 $D^(+)$ 零点 (而不是四个点各算一次): 每个 $D^(+)$ 零点贡献 $rm(e)^(2 rm(i) arg z_(n))$. 故乘积为 $exp[4 rm(i) sum_(j = 1)^(N) arg(z_(j))]$, 其中取 $arg z_(j) in (0, pi)$. 取连续对数支, 以下相位等式均按模 $2 pi$ 理解. 因此可得相位差条件
$
  arg(q_(-) / q_(+)) = 1 / (2 pi) integral_(Sigma) (ln(1 + rho(s) rho^(ast)(s^(ast)))) / s rm(d) s + 4 sum_(j = 1)^(N) arg(z_(j)).
$
特别的, 在无反射情形下, 相位差条件化为
$
  arg(q_(-) / q_(+)) = 4 sum_(j = 1)^(N) arg(z_(j)).
$

#remark[
  这里的相位差条件 (原稿称 $theta$ 条件; 因 $theta(z)$ 已表示 Jost 函数的相位, 这里改称相位差条件) 揭示了非零边界 NLS 方程中宏观边界与微观散射数据之间的物理一致性: 系统在空间两端 ($x -> pm infinity$) 的背景相位差 $Delta psi = psi_(-) - psi_(+) = arg(q_(-) / q_(+))$, 为系统内部所有孤子(离散谱) 的相位贡献与色散辐射 (连续谱) 的相位贡献之和. 本章讨论聚焦非零背景, 离散相位贡献由四元组的位置决定.
]

=== 无反射势情形

令 $U_(j) = (J_(-, 2)(xi_(j)))_(1)$, $X_(n) = (J_(-, 1)(xi_(n)^(ast)))_(1)$, $F_(j) = C_(j) rm(e)^(-2 rm(i) theta(xi_(j)))$. 对无反射数据, 取 @ch5-eq-singular-equation-12 和 @ch5-eq-singular-equation-21 的第一分量得
$
  U_(j) = rm(i) q_(-) / xi_(j) - sum_(k = 1)^(2 N)(F_(k)^(ast) X_(k)) / (xi_(j) - xi_(k)^(ast)),
$
$
  X_(n) = 1 + sum_(j = 1)^(2 N)(F_(j) U_(j)) / (xi_(n)^(ast) - xi_(j)).
$
相应的势为
$
  q = q_(-) + rm(i) sum_(n = 1)^(2 N) F_(n)^(ast) X_(n).
$
这里 $F_(n)^(ast) = C_(n)^(ast) rm(e)^(2 rm(i) theta(xi_(n)^(ast)))$, 与 @ch5-eq-residue-minus 的系数一致. 记 $c_(j)(z) = F_(j) / (z - xi_(j))$. 将 $U_(j)$ 代回第二式得
$
  X_(n) = 1 + rm(i) q_(-) sum_(j) (c_(j)(xi_(n)^(ast))) / xi_(j)
  - sum_(j, k) c_(j)(xi_(n)^(ast)) c_(k)(xi_(j)^(ast))^(ast) X_(k).
$ <ch5-eq-reflectionless-system>
这里共轭作用于整个 $c_(k)(xi_(j)^(ast))$, 因此分母为 $xi_(j) - xi_(k)^(ast)$.

=== NLS 方程的 $N$ 孤子解

引入记号
$
  X = (X_(1), X_(2), dots.c, X_(2 N))^(T), quad B = (B_(1), B_(2), dots.c, B_(2 N))^(T), A = (A_(n k))
$
其中
$
  B_(n) = 1 + rm(i) q_(-) sum_(j = 1)^(2 N) (c_(j)(xi_(n)^(ast))) / xi_(j), quad A_(n k) = sum_(j = 1)^(2 N) c_(j)(xi_(n)^(ast)) c_(k)(xi_(j)^(ast))^(ast),
$
则方程组 @ch5-eq-reflectionless-system 改写为
$
  M X = B, quad M = I + A = (M_(1), dots.c, M_(2 N)).
$
由 Cramer 规则可得
$
  X_(n) = (det M_(n)^("rep")) / (det M), quad n = 1, 2, dots.c, 2 N,
$
其中
$
  M_(n)^("rep") = (M_(1), dots.c, M_(n - 1), B, M_(n + 1), dots.c, M_(2 N)).
$
因此 NLS 方程的 $N$ 孤子解可表示为
$
  q(x, t) & = q_(-) + rm(i) / (det M) sum_(n = 1)^(2 N) Y_(n) det M_(n)^("rep"), \
          & = q_(-) + rm(i) Y M^(-1) B \
          & = q_(-) - rm(i) (det M^("aug")) / (det M),
$
其中 $Y_(n) = F_(n)^(ast)$, $M^("aug")$ 为带边矩阵. 由 Schur 补, $det M^("aug") = -(det M) Y M^(-1) B$, 上式适用于 $det M != 0$ 的区域.
$
  M^("aug") = mat(0, Y; B, M), quad Y = (Y_(1), Y_(2), dots.c, Y_(2 N)).
$
以上 $q$ 为常背景规范下的场. 乘回 $rm(e)^(2 rm(i) q_(0)^(2) t)$ 即得到 @ch5-eq-NLS 的解.

接下来的时间笔者要将注意力转移至利用 RH 方法激发怪波的研究上, 故该笔记暂缓更新. 2026.05.18
