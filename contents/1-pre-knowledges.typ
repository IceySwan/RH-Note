#import "/styles/lib.typ": *

= 预备知识

本章汇总了后续推导所需的线性代数与复分析预备知识, 不必顺序通读. 建议读者直接从第 2 章开始阅读, 遇到不熟悉的概念或定理时再回查本章即可.

== Plemelj 公式

#theorem[Abel 定理][
  设 $A(x) in CC^(n times n)$ 为矩阵值函数, 对矩阵微分方程 $Y_(x) = A Y$, 可得标量微分方程
  $
    (det Y)_(x) = tr(A) det Y
  $
  从而有
  $
    det Y(x) = det Y(x_(0)) dot exp(integral_(x_(0))^(x) tr(A(t)) rm(d) t)
  $
] <ch1-thm-Abel>

#proof[
  由行列式的求导公式有,
  $
    (det Y)_(x) = tr(adj(Y) Y_(x)),
  $
  其中 $adj(Y)$ 表示 $Y$ 的伴随矩阵. 代入 $Y_(x) = A Y$, 并利用迹的循环不变性, 得
  $
    (det Y)_(x) = tr(adj(Y) A Y) = tr(Y adj(Y) A).
  $
  根据伴随矩阵恒等式 $Y adj(Y) = (det Y) I$ 可得
  $
    (det Y)_(x) = tr((det Y) A) = tr(A) det Y ==> det Y(x) = c_(0) exp(integral_(x_(0))^(x) tr(A(t)) rm(d) t),
  $
  再令 $x = x_(0)$, 有 $c_(0) = det Y(x_(0))$, 即证.
]

#theorem[Morera 定理][
  如果 $f(z)$ 在单连通区域 $D$ 内连续, 且对于 $D$ 内任意闭曲线 $Sigma$, 有 $integral_(Sigma) f(z) rm(d) z = 0$, 则 $f(z)$ 在 $D$ 内解析.
] <ch1-thm-Morera>

#definition[Schwartz 空间][
  欧几里得空间 $RR^(n)$ 上的 Schwartz 空间 $cal(S)(RR^(n))$ 定义为
  $
    cal(S)(RR^(n)) = { f in C^(infinity)(RR^(n)) : norm(f)_(alpha, beta) = sup_(x in RR^(n)) abs(x^(alpha) partial_(beta) f(x)) < infinity, forall alpha, beta in NN^(n) }
  $
  其中 $alpha, beta$ 为多重指标, $partial_(beta) = partial_(x_(1))^(beta_(1)) dots.c partial_(x_(n))^(beta_(n))$. 这里 $f$ 称为速降函数或 Schwartz 函数.
]

简单来说, 速降函数是指当 $x -> pm infinity$ 时, 函数及任意阶导数趋近于零的速度比所有的多项式的倒数都快.

#lemma[Bellman--Grönwall 不等式][
  设 $u(t)$ 和 $g(t)$ 是定义在区间 $[t_(0), T]$ 上的非负连续函数, 且满足
  $
    u(t) <= A + integral_(t_(0))^(t) g(s) u(s) rm(d) s, quad t in [t_(0), T]
  $
  其中 $A$ 为常数, 则
  $
    u(t) <= A exp(integral_(t_(0))^(t) g(s) rm(d) s), quad t in [t_(0), T]
  $
] <ch1-def-Gronwall>

#theorem[Painleve 开拓定理][
  设 $D_(1), D_(2)$ 为两个没有公共点的区域, 边界为 $Gamma$, 并设 $f_(1)(z), f_(2)(z)$ 分别在 $D_(1), D_(2)$ 内解析, 在 $D_(1) + Gamma, D_(2) + Gamma$ 上连续, 且 $f_(1)(z) = f_(2)(z), forall z in Gamma$, 则
  $
    f(z) = cases(
      f_(1)(z) & z in D_(1),
      f_(1)(z) = f_(2)(z) quad & z in Gamma,
      f_(2)(z) & z in D_(2),
    )
  $
  在 $D_(1) + D_(2) + Gamma$ 内解析.
] <ch1-thm-Painleve>

#proof[
  显然 $f(z)$ 在 $D_(1) + D_(2) + Gamma$ 上连续, 根据 Morera 定理, 只需证明 $f(z)$ 沿任何闭曲线 $Sigma$ 的积分为 $0$.

  如果 $Sigma subset D_(1)$, 或 $Sigma subset D_(2)$, 则由 $f(z)$ 的解析性可得
  $
    integral_(Sigma) f(z) rm(d) z = 0,
  $
  如果 $Sigma$ 同时穿过 $D_(1), D_(2)$, 将 $Sigma$ 在 $D_(1), D_(2)$ 中的两段分别记为 $C_(1), C_(2)$, 将 $Gamma$ 在 $Sigma$ 内的弧段记为 $C_(gamma)$ (反向记为 $C_(gamma)^(-)$), 则
  $
    integral_(C_(1) + C_(gamma)) f(z) rm(d) z = 0, quad integral_(C_(2) + C_(gamma)^(-)) f(z) rm(d) z = 0.
  $
  故
  $
    integral_(Sigma) f(z) rm(d) z = integral_(C_(1) + C_(2)) f(z) rm(d) z = integral_(C_(1) + C_(gamma)) f(z) rm(d) z + integral_(C_(2) + C_(gamma)^(-)) f(z) rm(d) z = 0.
  $
]

#lemma[
  设 $Sigma$ 为有限分段光滑曲线, $f(xi)$ 在 $z in Sigma$ 处满足 $mu$ 次 Hölder 条件, 即存在常数 $M > 0$ 使得
  $
    abs(f(xi) - f(z)) <= M abs(xi - z)^(mu), quad forall xi in Sigma.
  $
  其中 $0 < mu <= 1$. 若 $z' -> z$ ($z' in CC without Sigma$) 时 $h slash d$ 有界, 其中
  $
    h = abs(z' - z), quad d = min_(xi in Sigma) abs(xi - z'),
  $
  则
  $
    lim_(z' -> z) 1 / (2 pi rm(i)) integral_(Sigma) (f(xi) - f(z)) / (xi - z') med rm(d) xi = 1 / (2 pi rm(i)) integral_(Sigma) (f(xi)
    - f(z)) / (xi - z) med rm(d) xi.
  $
]

#proof[
  由 Hölder 条件知右端积分绝对收敛. 任取 $epsilon > 0$, 将两式相减并按 $Sigma_(delta) = {xi in Sigma : abs(xi - z) <= delta}$ 拆分为 $Delta_(1) + Delta_(2)$:
  $
    1 / (2 pi rm(i)) integral_(Sigma) (f(xi) - f(z)) / (xi - z') med rm(d) xi - 1 / (2 pi rm(i)) integral_(Sigma) (f(xi) - f(z)) / (xi - z) med rm(d) xi
    = 1 / (2 pi rm(i)) integral_(Sigma) (z' - z) / (xi - z') dot (f(xi) - f(z)) / (xi - z) med rm(d) xi
    =: Delta_(1) + Delta_(2).
  $
  对 $Sigma_(delta)$ 上积分, 由 $h slash d$ 有界及 Hölder 条件得
  $
    abs(Delta_(1)) <= (h M) / (2 pi d) integral_(Sigma_(delta)) abs(xi - z)^(mu - 1) med abs(rm(d) xi) <= (h M) / (2 pi d) integral_(0)^(delta) t^(mu - 1) med rm(d) t = (h M delta^(mu)) / (2 pi d mu),
  $
  故可先固定足够小的 $delta > 0$, 使 $abs(Delta_(1)) < epsilon / 2$. 对 $xi in Sigma without Sigma_(delta)$, 当 $abs(z' - z) < delta / 2$ 时有 $abs(xi - z') > delta / 2$, 从而
  $
    abs(Delta_(2)) <= abs(z' - z) / (pi delta) integral_(Sigma without Sigma_(delta)) abs(f(xi) - f(z)) / abs(xi - z) med abs(rm(d) xi) -> 0 quad (z' -> z).
  $
  故当 $z'$ 充分接近 $z$ 时 $abs(Delta_(2)) < epsilon / 2$, 于是 $abs(Delta_(1) + Delta_(2)) < epsilon$, 引理得证.
]

#theorem[Plemelj 定理][
  承接上引理的条件, 设 $z in Sigma$ 为非端点的光滑点, 记 $Sigma$ 正向的左侧与右侧区域分别为 $Sigma_(+)$ 与 $Sigma_(-)$. 对 Cauchy 型积分
  $
    F(z') = 1 / (2 pi rm(i)) integral_(Sigma) f(xi) / (xi - z') med rm(d) xi, quad z' in CC without Sigma,
  $
  当 $z' -> z$ ($h slash d$ 有界) 时, 两侧边值 $F_(pm)(z) := lim_(z' -> z \ z' in Sigma_(pm)) F(z')$ 存在, 且满足
  $
    F_(pm)(z) = F(z) pm 1 / 2 f(z),
  $ <ch1-eq-Plemelj>
  其中 $F(z) = pv 1 / (2 pi rm(i)) integral_(Sigma) f(xi) / (xi - z) med rm(d) xi$ 为 Cauchy 主值积分.
]

#proof[
  先证正定向闭曲线情形. 记 $chi_(+) = 1$, $chi_(-) = 0$, 由 Cauchy 积分公式对 $z' in Sigma_(pm)$ 有 $1 / (2 pi rm(i)) integral_(Sigma) 1 / (xi - z') med rm(d) xi = chi_(pm)$, 于是
  $
    F(z') = 1 / (2 pi rm(i)) integral_(Sigma) (f(xi) - f(z)) / (xi - z') med rm(d) xi + chi_(pm) f(z).
  $
  由前引理令 $z' -> z$ ($z' in Sigma_(pm)$), 得
  $
    F_(pm)(z) = 1 / (2 pi rm(i)) integral_(Sigma) (f(xi) - f(z)) / (xi - z) med rm(d) xi + chi_(pm) f(z).
  $
  因 $z$ 为光滑点, 记 $Sigma_(r) = {xi in Sigma : abs(xi - z) <= r}$, 有 $pv 1 / (2 pi rm(i)) integral_(Sigma) 1 / (xi - z) med rm(d) xi = 1 / 2$, 故
  $
    1 / (2 pi rm(i)) integral_(Sigma) (f(xi) - f(z)) / (xi - z) med rm(d) xi
    = lim_(r -> 0^(+)) 1 / (2 pi rm(i)) integral_(Sigma without Sigma_(r)) (f(xi) - f(z)) / (xi - z) med rm(d) xi
    = F(z) - 1 / 2 f(z).
  $
  代回即得 $F_(pm)(z) = F(z) pm 1 / 2 f(z)$.

  若 $Sigma$ 为开曲线, 补充分段光滑曲线 $Sigma'$ 使 $Sigma union Sigma'$ 为正定向闭曲线, 并令 $f|_(Sigma') = 0$. 因 $z$ 非端点故 $z in.not Sigma'$, $F(z')$ 与 $F(z)$ 的积分域均可等价延拓至 $Sigma union Sigma'$, 直接套用闭曲线情形即得证.
]

#remark[
  若 $z in Sigma$ 为角点, 记其两条单侧切线在 $Sigma_(+)$ 一侧的夹角为 $alpha in (0, 2 pi)$, 则 $pv 1 / (2 pi rm(i)) integral_(Sigma) 1 / (xi - z) med rm(d) xi = alpha / (2 pi)$. 与上同理可得
  $
    F_(+)(z) = F(z) + (1 - alpha / (2 pi)) f(z), quad
    F_(-)(z) = F(z) - alpha / (2 pi) f(z).
  $ <ch1-eq-arc-Plemelj>
  当 $alpha = pi$ 时退化为 @ch1-eq-Plemelj.
]

#definition[Plemelj 公式][
  由 @ch1-eq-Plemelj, @ch1-eq-arc-Plemelj 可以看出, 无论 $z$ 是正则点还是角点, 都有
  $
    F_(+)(z) - F_(-)(z) & = f(z), quad z in Sigma \
    F_(+)(z) + F_(-)(z) & = 1 / (pi rm(i)) integral_(Sigma) f(xi) / (xi - z) rm(d) xi =: H(f)(z)
  $
  称为标量 RH 问题, 其解可用 Cauchy 积分给出
  $
    F(z) = A + 1 / (2 pi rm(i)) integral_(Sigma) f(xi) / (xi - z) rm(d) xi, quad z in CC
  $
  其中 $A$ 为任意常数, 一般被边值或渐进条件决定, 这一公式被称为 Plemelj 公式.
]

对于如下 RH 问题
$
  G_(+)(z) = G_(-)(z) v(z), quad z in Sigma
$
只需两边取对数变换则有
$
  ln G_(+)(z) - ln G_(-)(z) = ln v(z), quad z in Sigma
$
由 Plemelj 公式, 则有
$
  ln G(z) = A + 1 / (2 pi rm(i)) integral_(Sigma) (ln v(xi)) / (xi - z) rm(d) xi ==> G(z) = B exp(1 / (2 pi rm(i)) integral_(Sigma) (ln v(xi)) / (xi - z) rm(d) xi), quad z in CC without Sigma,
$
其中 $B$ 为任意常数.

== 矩阵 RH 问题

#definition[RH 问题][
  设 $Sigma$ 为复平面 $CC$ 内的有向路径, 假设存在一个 $Sigma^(0)$ 上的光滑映射 $v(z) : Sigma -> G L(n, CC)$, 则 $(Sigma, v)$ 决定了一个 RH 问题, 寻找一个 $n$ 阶矩阵 $M(z)$ 满足
  $
    M(z) "在" CC without Sigma "上解析", quad M_(pm)(z) = lim_(z' -> z, z' in Sigma_(pm)) M(z'),
  $ <ch1-eq-RH-analytic>
  $
    M_(+)(z) = M_(-)(z) v(z), quad z in Sigma,
  $ <ch1-eq-RH-jump>
  $
    M(z) -> I, quad z -> infinity.
  $ <ch1-eq-RH-asymptotic>
  其中 $M_(pm)$ 表示在正负区域内 $z' -> z$ 时的极限, $Sigma$ 称为跳跃曲线, $v(z)$ 称为跳跃矩阵.
]

根据 Beals--Coifman 定理, 如上 RH 问题的解可通过如下方式构造: 不妨设跳跃矩阵 $v(z)$ 具有如下分解
$
  v = (b_(-))^(-1) b_(+)
$
由此, 可构造
$
  w_(+) = b_(+) - I, quad w_(-) = I - b_(-), quad w = w_(+) + w_(-) = b_(+) - b_(-),
$
进一步可定义 Cauchy 投影算子
$
  (C_(pm) f)(z) = lim_(z' -> z in Sigma \ z' in pm Sigma) 1 / (2 pi rm(i)) integral_(Sigma) f(xi) / (xi - z') rm(d) xi, quad z in Sigma
$ <ch1-eq-Cauchy-projection>
则可以证明如果 $f(z) in L^(2)(Sigma)$, 则 $C_(pm) : L^(2) -> L^(2)$ 是有界算子, 且 $C_(+) - C_(-) = I$, 再定义算子
$
  C_(w) f = C_(+)(f w_(-)) + C_(-)(f w_(+))
$ <ch1-eq-Cauchy-projection-operator>
则 $C_(w) : L^(2) inter L^(infinity) -> L^(2)$ 是有界算子.

#theorem[Beals--Coifman 定理][
  设 $det v = 1$, 算子 $I - C_(w)$ 在 $L^(2)(Sigma)$ 上可逆, $mu in I + L^(2)(Sigma)$ 是奇异积分方程
  $
    (I - C_(w)) mu = I
  $ <ch1-eq-RH-singular-integral>
  的唯一解, 则
  $
    M(z) = I + 1 / (2 pi rm(i)) integral_(Sigma) (mu(xi) w(xi)) / (xi - z) rm(d) xi
  $ <ch1-eq-RH-solution-matrix>
  是上述 RH 问题的唯一解, 且该 RH 问题的可解性等价于奇异积分方程 @ch1-eq-RH-singular-integral 的可解性.
]

#proof[
  只需验证 @ch1-eq-RH-solution-matrix 满足跳跃条件与唯一性. 由 $C_(pm)$ 及 $C_(w)$ 的定义, 并利用 $C_(+) - C_(-) = I$ 与 $C_(w) mu = mu - I$, 得
  $
    M_(+) & = I + C_(+)(mu w) = I + C_(+)(mu w_(-)) + C_(+)(mu w_(+)) \
          & = I + C_(+)(mu w_(-)) + C_(-)(mu w_(+)) + mu w_(+) \
          & = I + C_(w)(mu) + mu w_(+) = mu (I + w_(+)) = mu b_(+).
  $
  同理有 $M_(-) = mu (I - w_(-)) = mu b_(-)$, 于是
  $
    M_(+)(z) = mu b_(+) = mu b_(-) (b_(-))^(-1) b_(+) = M_(-)(z) v(z).
  $

  下证唯一性. 对 @ch1-eq-RH-jump 取行列式并由 $det v = 1$ 得 $det M_(+) = det M_(-)$, 故由 Painlevé 开拓定理知 $det M$ 在 $CC$ 上解析; 再由 @ch1-eq-RH-asymptotic 有 $det M(z) -> 1$ ($z -> infinity$), 由 Liouville 定理得 $det M equiv 1$, 故 $M(z)$ 处处可逆.

  设 $tilde(M)$ 为另一解, 同理可逆. 在 $Sigma$ 上有
  $
    (M tilde(M)^(-1))_(+) = M_(+) tilde(M)_(+)^(-1) = M_(-) v (tilde(M)_(-) v)^(-1) = M_(-) tilde(M)_(-)^(-1) = (M tilde(M)^(-1))_(-).
  $
  同理由 Painlevé 开拓定理及 Liouville 定理, 结合 $M, tilde(M) -> I$ ($z -> infinity$), 得 $M tilde(M)^(-1) equiv I$, 即 $M = tilde(M)$.
]

#remark[
  由 RH 问题解的唯一性, 解 $M$ 与跳跃矩阵 $v$ 的分解无关 (但 $mu$ 依赖于分解). 取平凡分解
  $
    b_(-) = I, quad b_(+) = v,
  $
  则 $w_(-) = 0, w_(+) = v - I, w = v - I$, 且
  $
    C_(w) f = C_(+)(f w_(-)) + C_(-)(f w_(+)) = C_(-)(f(v - I)), quad mu = (I - C_(w))^(-1) I.
  $
  于是 RH 问题的解可写为
  $
    M(z) = I + 1 / (2 pi rm(i)) integral_(Sigma) (mu(xi) (v(xi) - I)) / (xi - z) rm(d) xi.
  $ <ch1-eq-RH-solution>
]
#problem[
  RH 方法的关键思想是改变积分路径: 通过跳跃矩阵的分解对积分路径作形变, 再取极限去掉跳跃矩阵为单位阵的部分, 把问题化为可解的 RH 问题. 一个自然的问题是: 为什么可以扔掉跳跃矩阵为单位阵的路径? 换句话说, 为什么这类路径对 RH 问题的解没有贡献?
]
由表达式 @ch1-eq-RH-solution 可以直接看出. 将积分路径分解为 $Sigma = Sigma_(1) + Sigma_(2)$, 且
$
  v(z) = cases(
    v_(1)(z) != I quad & z in Sigma_(1)\,,
    I & z in Sigma_(2)\,
  )
$
则在 $Sigma_(1)$ 上 $v - I = v_(1) - I != 0$, 在 $Sigma_(2)$ 上 $v - I = 0$, 故
$
  M(z) & = I + 1 / (2 pi rm(i)) integral_(Sigma) (mu(xi) (v(xi) - I)) / (xi - z) rm(d) xi \
  & = I + 1 / (2 pi rm(i)) integral_(Sigma_(1)) (mu(xi) (v_(1)(xi) - I)) / (xi - z) rm(d) xi + 1 / (2 pi rm(i)) integral_(Sigma_(2)) (mu(xi) (I - I)) / (xi - z) rm(d) xi \
  & = I + 1 / (2 pi rm(i)) integral_(Sigma_(1)) (mu(xi) (v_(1)(xi) - I)) / (xi - z) rm(d) xi.
$
因此 RH 问题 $(Sigma, v)$ 与 $(Sigma_(1), v_(1))$ 的解相同, 即跳跃矩阵为单位阵的路径 $Sigma_(2)$ 对 RH 问题的解没有贡献, 可以舍去, 只需求 $Sigma_(1)$ 上的 RH 问题.
// 从积分表示看, $Sigma_2$ 上的被积函数为零; 从跳跃条件看, $Sigma_2$ 上 $M_+ = M_-$, 由 Painlevé 开拓定理, 解可跨过 $Sigma_2$ 解析延拓.

#lemma[
  设 $A, B$ 为 $n$ 阶复矩阵, 且 $A B = B A$. 对 $A$ 的任意特征值 $lambda$, 特征子空间 $E_(lambda) (A) := ker(A - lambda I)$ 在 $B$ 的作用下保持不变, 即
  $
    B E_(lambda)(A) subset.eq E_(lambda)(A).
  $
  特别地, 若 $A$ 有 $n$ 个互不相同的特征值 $lambda_(1), dots.h, lambda_(n)$, 且
  $
    A r_(i) = lambda_(i) r_(i), quad i = 1, dots.h, n,
  $
  则存在 $mu_(i) in CC$ 使得
  $
    B r_(i) = mu_(i) r_(i), quad i = 1, dots.h, n.
  $
  因而 $r_(1), dots.h, r_(n)$ 构成 $A, B$ 的一组公共特征向量基, 且 $A, B$ 可同时对角化.
] <ch1-lem-commuting-matrices>

#proof[
  任取 $v in E_(lambda) (A)$, 则
  $
    (A - lambda I) B v = B (A - lambda I) v = 0.
  $
  因而 $B v in E_(lambda) (A)$, 即 $B E_(lambda) (A) subset.eq E_(lambda) (A)$.

  设 $A$ 有 $n$ 个互异特征值, $E_(lambda_(i))(A) = span {r_(i)}$. 由于 $B r_(i) in E_(lambda_(i))(A)$, $exists mu_(i) in CC$ 使得 $B r_(i) = mu_(i) r_(i)$. 令 $R = (r_(1), dots.h, r_(n))$, 则 $R$ 可逆, 且
  $
    R^(-1) A R = diag(lambda_(1), dots.h, lambda_(n)), quad R^(-1) B R = diag(mu_(1), dots.h, mu_(n)).
  $
]

#remark[
  由 $A B = B A$ 也易见 $B rm(e)^(A x) = rm(e)^(A x) B$.
]
#corollary[
  考虑常系数齐次线性方程组
  $
    (rm(d) y) / (rm(d) x) = A y.
  $ <ch1-eq-linear-system>

  设 $A in CC^(n times n)$ 有 $n$ 个互不相同的特征值 $lambda_(1), dots.h, lambda_(n)$, 相应的特征向量为 $r_(1), dots.h, r_(n)$. 则
  $
    Phi(x) = (rm(e)^(lambda_(1) x) r_(1), rm(e)^(lambda_(2) x) r_(2), dots.h, rm(e)^(lambda_(n) x) r_(n)) = R diag(rm(e)^(lambda_(1) x), dots.h, rm(e)^(lambda_(n) x))
  $
  为方程 @ch1-eq-linear-system 的基解矩阵, 其中 $R = (r_(1), dots.h, r_(n))$.
]
#corollary[
  现考虑常系数偏微分方程组
  $
    (partial y) / (partial x) = A y, quad (partial y) / (partial t) = B y.
  $

  设 $A, B$ 为 $n$ 阶矩阵, 满足 $A B = B A$, 且 $A$ 有 $n$ 个互不相同的特征值. 记
  $
    A r_(i) = lambda_(i) r_(i), quad B r_(i) = mu_(i) r_(i).
  $
  则上述方程组的规范化基解矩阵为
  $
    F(x, t) = rm(e)^(A x) rm(e)^(B t) = rm(e)^(A x + B t) = R diag(rm(e)^(lambda_(1) x + mu_(1) t), dots.h, rm(e)^(lambda_(n) x + mu_(n) t)) R^(-1),
  $
  其中 $F(0, 0) = I$. 因而方程组的一般解为 $y(x, t) = rm(e)^(A x + B t) c_(0)$, 其中 $c_(0) in CC^(n)$ 为常向量. 同理有
  $
    Phi(x, t) = F(x, t) R = (rm(e)^(lambda_(1) x + mu_(1) t) r_(1), dots.h, rm(e)^(lambda_(n) x + mu_(n) t) r_(n))
  $
  也是该方程组的基解矩阵.
]

#proof[
  对任意解 $y(x, t)$, 由 $partial_(x) y = A y$ 可记 $y(x, t) = rm(e)^(A x) c(t)$, 代入 $partial_(t) y = B y$ 并利用 $A B = B A$ 得
  $
    rm(e)^(A x) c'(t) = B rm(e)^(A x) c(t) = rm(e)^(A x) B c(t) ==> c'(t) = B c(t) ==> c(t) = rm(e)^(B t) c_(0).
  $
  从而 $y(x, t) = rm(e)^(A x) rm(e)^(B t) c_(0) = rm(e)^(A x + B t) c_(0)$.
]

#lemma[Riemann--Lebesgue 引理][
  设 $f in L^(1)(a, b)$, 则
  $
    lim_(k -> +infinity) integral_(a)^(b) f(x) rm(e)^(rm(i) k x) rm(d) x = 0.
  $
]

#proof[
  先证阶梯函数情形. 设
  $
    s(x) = sum_(j = 1)^(m) c_(j) chi_([x_(j - 1), x_(j)))(x), quad a = x_(0) < x_(1) < dots.c < x_(m) = b,
  $
  其中 $chi_(I)$ 表示区间 $I$ 的示性函数. 则
  $
    integral_(a)^(b) s(x) rm(e)^(rm(i) k x) rm(d) x = sum_(j = 1)^(m) c_(j) integral_(x_(j - 1))^(x_(j)) rm(e)^(rm(i) k x) rm(d) x = sum_(j = 1)^(m) c_(j) (rm(e)^(rm(i) k x_(j)) - rm(e)^(rm(i) k x_(j - 1))) / (rm(i) k).
  $
  因而
  $
    abs(integral_(a)^(b) s(x) rm(e)^(rm(i) k x) rm(d) x) <= 2 / abs(k) sum_(j = 1)^(m) abs(c_(j)) -> 0 quad (k -> +infinity).
  $

  现设 $f in L^(1)(a, b)$, 并任取 $epsilon > 0$. 由阶梯函数在 $L^(1)(a, b)$ 中的稠密性, 存在阶梯函数 $s$ 使得
  $
    norm(f - s)_(L^(1)(a, b)) < epsilon / 2.
  $
  于是对任意 $k != 0$,
  $
    abs(integral_(a)^(b) f(x) rm(e)^(rm(i) k x) rm(d) x)
    & <= abs(integral_(a)^(b) (f(x) - s(x)) rm(e)^(rm(i) k x) rm(d) x) + abs(integral_(a)^(b) s(x) rm(e)^(rm(i) k x) rm(d) x) \
    & <= norm(f - s)_(L^(1)(a, b)) + abs(integral_(a)^(b) s(x) rm(e)^(rm(i) k x) rm(d) x) \
    & < epsilon / 2 + abs(integral_(a)^(b) s(x) rm(e)^(rm(i) k x) rm(d) x).
  $
  对上述固定的 $s$, 由阶梯函数情形, 存在 $K > 0$, 使得当 $k >= K$ 时
  $
    abs(integral_(a)^(b) s(x) rm(e)^(rm(i) k x) rm(d) x) < epsilon / 2.
  $
  故当 $k >= K$ 时,
  $
    abs(integral_(a)^(b) f(x) rm(e)^(rm(i) k x) rm(d) x) < epsilon.
  $
  由于 $epsilon > 0$ 任意, 结论成立.
]

#definition[Schur 补][
  设分块矩阵
  $
    X = mat(A, B; C, D) in CC^((m + n) times (m + n)),
  $
  其中 $A in CC^(m times m)$, $B in CC^(m times n)$, $C in CC^(n times m)$, $D in CC^(n times n)$.
  - 若 $A$ 可逆, 称 $n times n$ 矩阵 $X \/ A := D - C A^(-1) B$ 为 $X$ 关于 $A$ 的 Schur 补;
  - 若 $D$ 可逆, 称 $m times m$ 矩阵 $X \/ D := A - B D^(-1) C$ 为 $X$ 关于 $D$ 的 Schur 补.
] <ch1-def-Schur-complement>

#theorem[Schur 补行列式公式][
  对 @ch1-def-Schur-complement 中的分块矩阵 $X = mat(A, B; C, D)$, 有:
  + 若 $A$ 可逆, 则
    $
      det mat(A, B; C, D) = det A dot det(D - C A^(-1) B).
    $ <ch1-eq-Schur-det-A>
  + 若 $D$ 可逆, 则
    $
      det mat(A, B; C, D) = det D dot det(A - B D^(-1) C).
    $ <ch1-eq-Schur-det-D>
] <ch1-thm-Schur>

#proof[
  当 $A$ 可逆时, 对 $X$ 左乘单位下三角分块矩阵以消去左下子块 $C$:
  $
    mat(I_(m), 0; -C A^(-1), I_(n)) mat(A, B; C, D) = mat(A, B; 0, D - C A^(-1) B).
  $
  两边取行列式, 注意左端第一个矩阵为单位下三角分块矩阵 (行列式为 $1$), 右端为上三角分块矩阵, 于是
  $
    det mat(A, B; C, D) = det A dot det(D - C A^(-1) B).
  $

  当 $D$ 可逆时, 对 $X$ 左乘单位上三角分块矩阵以消去右上子块 $B$:
  $
    mat(I_(m), -B D^(-1); 0, I_(n)) mat(A, B; C, D) = mat(A - B D^(-1) C, 0; C, D).
  $
  同理两边取行列式, 右端为下三角分块矩阵, 即得
  $
    det mat(A, B; C, D) = det D dot det(A - B D^(-1) C).
  $
]

#corollary[
  设 $M in CC^(N times N)$ 可逆, $u, w in CC^(N)$ 为列向量, 则加边矩阵满足
  $
    det mat(0, u^(T); w, M) = -det M dot u^(T) M^(-1) w.
  $ <ch1-eq-bordered-determinant>
]
