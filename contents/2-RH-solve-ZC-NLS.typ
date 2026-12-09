#import "/styles/lib.typ": *

= RH 方法求解零边界的 NLS 方程 <ch2-chap-ZC-NLS>

本章节我们以聚焦 NLS 方程为例, 介绍 RH 方法求解零边界非线性偏微分方程的基本步骤. 主要参考复旦大学范恩贵老师的讲义 @Fan-RH 的第五章.

== 聚焦 NLS 方程

对于二阶 AKNS 系统, 为表示方便, 我们引入 Pauli 矩阵
$
  sigma_(1) = mat(0, 1; 1, 0), quad
  sigma_(2) = mat(0, -rm(i); rm(i), 0), quad
  sigma_(3) = mat(1, 0; 0, -1),
$
下文如无特别声明, 默认 $sigma_(i), (i = 1, 2, 3)$ 表示 Pauli 矩阵.

=== 特征函数

考虑聚焦 NLS 方程
$
  rm(i) q_(t)(x, t) + q_(x x)(x, t) + 2 q(x, t) abs(q(x, t))^(2) = 0,
$ <ch2-eq-NLS>
满足的初值问题 $q(x, 0) = q_(0)(x) in cal(S)(RR)$, 其中 $cal(S)(RR)$ 表示 Schwartz 空间.

方程 @ch2-eq-NLS 具有如下矩阵形式的 Lax 对
$
  Phi_(x) & = -rm(i) specvar sigma_(3) Phi + Q Phi, \
  Phi_(t) & = -2 rm(i) specvar^(2) sigma_(3) Phi + R Phi,
$ <ch2-eq-NLS-Lax>
其中
$
  Q = mat(, q; -q^(ast),), quad
  R = 2 specvar Q - rm(i) (Q^(2) + Q_(x)) sigma_(3),
$
易见 @ch2-eq-NLS-Lax 满足零曲率方程 $U_(t) - V_(x) + [U, V] = 0$, 即
$
  (Q - rm(i) specvar sigma_(3))_(t) - (R - 2 rm(i) specvar^(2) sigma_(3))_(x) + [Q - rm(i) specvar sigma_(3), R - 2 rm(i) specvar^(2) sigma_(3)] = 0.
$

=== 渐近性

由于 $q_(0)(x) in cal(S)(RR)$, 且 $q(x, t), q_(x)(x, t) -> 0, (x -> plus.minus infinity)$, 故 $abs(x)$ 足够大时, $Q, R$ 可忽略, 从而 Lax 对 @ch2-eq-NLS-Lax 可近似为
$
  Phi_(x) ~ -rm(i) specvar sigma_(3) Phi, quad Phi_(t) ~ -2 rm(i) specvar^(2) sigma_(3) Phi
$
可得渐近形式的 Jost 解 $Phi ~ rm(e)^(-rm(i) theta(specvar) sigma_(3))$, 其中 $theta(specvar) = specvar x + 2 specvar^(2) t$. 下面为表示方便, 不妨记
$E := rm(e)^(rm(i) theta(specvar) sigma_(3))$.
做变换 $J(x, t, specvar) = Phi(x, t, specvar) E$, 则有
$
  E^(-1) = rm(e)^(-rm(i) theta(specvar) sigma_(3)), quad J(x, t, specvar) -> I, quad (x -> plus.minus infinity)
$ <ch2-eq-Jost-normalization>
由 $E_(x) = rm(i) specvar sigma_(3) E$, $E_(t) = 2 rm(i) specvar^(2) sigma_(3) E$ 可得
$
  J_(x) = Phi_(x) E + Phi E (rm(i) sigma_(3) specvar), quad
  J_(t) = Phi_(t) E + Phi E (2 rm(i) sigma_(3) specvar^(2))
$
代入 Lax 对 @ch2-eq-NLS-Lax, 并注意 $J = Phi E$, 得
$
  J_(x) & = (Q Phi - rm(i) specvar sigma_(3) Phi) E + Phi E (rm(i) sigma_(3) specvar) = Q J - rm(i) specvar sigma_(3) J + rm(i) specvar J sigma_(3), \
  J_(t) & = (R Phi - 2 rm(i) specvar^(2) sigma_(3) Phi) E + Phi E (2 rm(i) sigma_(3) specvar^(2)) = R J - 2 rm(i) specvar^(2) sigma_(3) J + 2 rm(i) specvar^(2) J sigma_(3),
$
即
$
  J_(x) + rm(i) specvar [sigma_(3), J] = Q J
$ <ch2-eq-Jost-x>
$
  J_(t) + 2 rm(i) specvar^(2) [sigma_(3), J] = R J
$ <ch2-eq-Jost-t>

为表示方便不妨记 $hat(sigma)_(3) X := [sigma_(3), X], hat(E) X := E X E^(-1)$, 其中 $hat(E) = rm(e)^(rm(i) theta(specvar) hat(sigma)_(3))$, 则在 @ch2-eq-Jost-x 两边左乘 $E$、右乘 $E^(-1)$:
$
  E J_(x) E^(-1) + rm(i) specvar [sigma_(3), E J E^(-1)] = E (Q J) E^(-1),
$
对 $t$ 同理, 故有 Lax 对的全微分形式
$
  rm(d)(hat(E) J) = hat(E) [ (Q rm(d) x + R rm(d) t) J ]
$ <ch2-eq-Jost-total-differential>

为构造规范的 Riemann-Hilbert 问题, 即其解在 $specvar -> infinity$ 时渐近于单位阵, 现只需证明 $J -> I (specvar -> infinity)$.

#proof[
  在无穷远点对 $J$ 做渐近展开
  $
    J = J^((0)) + 1 / specvar J^((1)) + O(specvar^(-2)), quad specvar -> infinity.
  $
  其中 $J^((0)), J^((1))$ 与 $specvar$ 无关. 代入 @ch2-eq-Jost-x, 比较 $specvar^(1)$ 与 $specvar^(0)$ 项:
  $
    specvar^(1) & : quad [sigma_(3), J^((0))] = 0 ==> J^((0)) "为对角阵", \
    specvar^(0) & : quad J_(x)^((0)) + rm(i) [sigma_(3), J^((1))] = Q J^((0)) ==> tr(J_(x)^((0))) = tr(Q J^((0))) = 0.
  $ <ch2-eq-Jost-taylor-compare>
  另一方面, 由 $det J = 1, tr J_(x)^((0)) = 0$ 及 Abel 定理可得 $J_(x)^((0)) = 0$, 所以 $J^((0))$ 是与 $x$ 无关的常对角阵, 因此可交换极限次序:
  $
    lim_(x -> -infinity) lim_(specvar -> infinity) J
    = lim_(specvar -> infinity) lim_(x -> -infinity) J^((0)) + O(specvar^(-1)) = I.
  $
  故 $J -> I (specvar -> infinity)$.
]

将 $J^((0)) = I$ 带入 @ch2-eq-Jost-taylor-compare 比较对应元素可得
$
  q(x, t) = 2 rm(i) (J^((1)))_(1 2) = 2 rm(i) lim_(specvar -> infinity) (specvar J)_(1 2)
$ <ch2-eq-potential-reconstruct>

#remark[
  上式可将 NLS 方程与特征函数联系起来, 接下来将特征函数与 RH 问题建立联系. 从而 NLS 方程的解可用 RH 问题的解表示, 然后通过 RH 问题反解出 NLS 方程的解, 即
  $
    "NLS" harpoons.rtlb "特征函数" harpoons.rtlb "RH 问题"
  $
]

== 解析性与对称性 <ch2-sec-analytic-symmetry>

由于 @ch2-eq-Jost-total-differential 为全微分形式, 积分与路径无关, 故选择两个特殊路径:
$
  (-infinity, t) -> (x, t), quad (+infinity, t) -> (x, t)
$
因此可获得两个 Jost 矩阵
$
  J_(-) = I + integral_(-infinity)^(x) rm(e)^(-rm(i) specvar (x - y) sigma_(3)) Q J_(-) rm(e)^(rm(i) specvar (x - y) sigma_(3)) rm(d) y, quad
  J_(+) = I + integral_(+infinity)^(x) rm(e)^(-rm(i) specvar (x - y) sigma_(3)) Q J_(+) rm(e)^(rm(i) specvar (x - y) sigma_(3)) rm(d) y.
$ <ch2-eq-Jost-volterra>
#proof[
  由 @ch2-eq-Jost-total-differential, 沿 $t$ 不变的方向有 $(hat(E) J)_(x) = hat(E) (Q J)$, 从 $-infinity$ 积分到 $x$:
  $
    hat(E) J |_(-infinity)^(x) = integral_(-infinity)^(x) hat(E) (Q J) rm(d) y.\
    "LHS" = hat(E) J - hat(E) I, quad "RHS" = integral_(-infinity)^(x) hat(E) (Q J) rm(d) y
  $
  两边同时乘以 $hat(E)^(-1)$ 即得 $J_(-)$. 同理从 $+infinity$ 积到 $x$ 可得 $J_(+)$.
]


显然, 其仍具有如下性质 $J_(pm) -> I, (x -> pm infinity)$, 因解析区域不同, $specvar -> infinity$ 时的渐近性将在下一节展示

由于 $Phi_(pm) = J_(pm) E^(-1)$ 为 Lax 对的两个解, 而 Lax 对为一阶齐次线性方程组, 故这两个解线性相关, 即存在与 $x, t$ 无关的矩阵 $S(specvar)$ 使 $Phi_(-) = Phi_(+) S$, 等价地
$
  J_(-)(x, t, specvar) E^(-1) = J_(+)(x, t, specvar) E^(-1) S(specvar), quad
  S(specvar) = mat(s_(1 1)(specvar), s_(1 2)(specvar); s_(2 1)(specvar), s_(2 2)(specvar))
$ <ch2-eq-Jost-scattering-relation>
其中矩阵 $S(specvar)$ 与 $x, t$ 无关, 称为谱函数矩阵 (散射矩阵).

再由 $J = Phi E$ 可知 $det(J_(pm)) = det(Phi_(pm))$. 又因为 $tr(Q - rm(i) specvar sigma_(3)) = tr(R - 2 rm(i) specvar^(2) sigma_(3)) = 0$, 由 Abel 定理可得
$
  det(Phi_(pm))_(x) = det(Phi_(pm))_(t) = 0
$
故有 $det(J_(pm))_(x) = det(J_(pm))_(t) = 0$, 这说明 $det(J_(pm))$ 与 $x, t$ 无关, 再由渐近性可得
$
  det(J_(pm)) = lim_(abs(x) -> infinity) det(J_(pm)) = 1
$ <ch2-eq-Jost-determinant>
故对 @ch2-eq-Jost-scattering-relation 两边取行列式 (注意 $det E = 1$) 有 $det S(specvar) = 1$.
// 2026-11-29 7:10 看到这里 待更新
// deepseek 4.1f 数学能力很差, 需要仔细核对重写信息
=== 解析性

下面我们考虑特征函数 $J_(pm)$ 和谱矩阵 $S(specvar)$ 的解析性, 记 $J_(-)$ 的分列表示为 $J_(-) = ([J_(-)]_(1), [J_(-)]_(2))$, 则由积分方程 @ch2-eq-Jost-volterra 可得如下 Volterra 积分方程.
$
  [J_(-)]_(1) &= mat(1; 0) + integral_(-infinity)^(x) mat(1, ; , rm(e)^(2 rm(i) specvar (x - y))) Q [J_(-)]_(1) rm(d) y, \
  [J_(-)]_(2) &= mat(0; 1) + integral_(-infinity)^(x) mat(rm(e)^(-2 rm(i) specvar (x - y)), ; , 1) Q [J_(-)]_(2) rm(d) y.
$ <ch2-eq-Volterra-minus-1>
对 $J_(+)$ 完全类似, 积分路径换成从 $+infinity$ 到 $x$.

// #remark[
//   上面 Volterra 积分的推导: 考虑到 $rm(e)^(hat(sigma)_(3)) X = rm(e)^(sigma_(3)) X rm(e)^(-sigma_(3))$, 故有
//   $
//     J_(-) & = I + integral_(-infinity)^(x) rm(e)^(-rm(i) specvar (x - y) hat(sigma)_(3)) (P J_(-)) rm(d) y = I + integral_(-infinity)^(x) rm(e)^(-rm(i) specvar (x - y) sigma_(3)) P rm(e)^(rm(i) specvar (x - y) sigma_(3)) J_(-) rm(d) y \
//     & = I + integral_(-infinity)^(x) mat(, q rm(e)^(-2 rm(i) specvar (x - y)); -q^(ast) rm(e)^(2 rm(i) specvar (x - y)),) J_(-) rm(d) y,
//   $
// ] // 这个 remark 有错误, 需要仔细考虑

#proposition[
  若 $q in L^(1)(RR)$, 则特征函数 $J_(pm)$ 具有如下解析性:
  - $[J_(-)]_(1)$ 与 $[J_(+)]_(2)$ 在 $CC_(+)$ 上解析, 且连续到实轴;
  - $[J_(-)]_(2)$ 与 $[J_(+)]_(1)$ 在 $CC_(-)$ 上解析, 且连续到实轴.
]
#proof[
  下证 $[J_(-)]_(1)$ 的解析性, 其余同理. 对于 @ch2-eq-Volterra-minus-1, 由于 $y < x$, 有
  $
    abs(rm(e)^(2 rm(i) specvar (x - y))) = rm(e)^(-2 (x - y) Im(specvar)), quad
    abs(rm(e)^(-2 rm(i) specvar (x - y))) = rm(e)^(2 (x - y) Im(specvar)),
  $
  故当 $Im(specvar) >= 0$ 时 $abs(rm(e)^(2 rm(i) specvar (x - y))) <= 1$.

  Step1. 解的存在性: 事实上方程 @ch2-eq-Volterra-minus-1 有如下 Neumann 级数分解
  $
    [J_(-)]_(1) = sum_(n = 0)^(infinity) c_(n)(x, specvar), quad
    c_(n + 1) = integral_(-infinity)^(x) mat(0, q; -q^(ast) rm(e)^(2 rm(i) specvar (x - y)), 0) c_(n)(y, specvar) rm(d) y,
  $ <ch2-eq-Neumann-series>
  其中 $c_(0) = (1, 0)^(T)$. 其分量形式为
  $
    c_(n + 1)^((1))(x, specvar) = integral_(-infinity)^(x) q(y) c_(n)^((2))(y, specvar) rm(d) y, quad
    c_(n + 1)^((2))(x, specvar) = integral_(-infinity)^(x) rm(e)^(2 rm(i) specvar (x - y)) p(y) c_(n)^((1))(y, specvar) rm(d) y,
  $
  其中 $c_(n) = (c_(n)^((1)), c_(n)^((2)))^(T), p = -q^(ast)$. 由 $c_(0)^((2)) = 0$ 得 $c_(2 n + 1)^((1)) = c_(2 n)^((2)) = 0$, 故上面方程可简化为
  $
    c_(2 n)^((1))(x, specvar) = integral_(-infinity)^(x) q(y) c_(2 n - 1)^((2))(y, specvar) rm(d) y, quad
    c_(2 n + 1)^((2))(x, specvar) = integral_(-infinity)^(x) rm(e)^(2 rm(i) specvar (x - y)) p(y) c_(2 n)^((1))(y, specvar) rm(d) y.
  $
  对上面方程组进一步简化, 引入如下恒等式
  $
    1 / j! integral_(-infinity)^(x) abs(f(xi)) [integral_(-infinity)^(xi) abs(f(eta)) rm(d) eta]^(j) rm(d) xi
    = & 1 / (j + 1)! integral_(-infinity)^(x) rm(d) / (rm(d) xi) [integral_(-infinity)^(xi) abs(f(eta)) rm(d) eta]^(j + 1) rm(d) xi \
    = & 1 / (j + 1)! [integral_(-infinity)^(x) abs(f(xi)) rm(d) xi]^(j + 1) quad (f in L^(1)(RR)).
  $ <ch2-eq-Neumann-identity>
  利用归纳法可证明当 $Im(specvar) >= 0$ 时, 有
  $
    abs(c_(2 n + 1)^((2))) <= (u^(n + 1)(x)) / (n + 1)! (v^(n)(x)) / n!, quad abs(c_(2 n)^((1))) <= (u^(n)(x)) / n! (v^(n)(x)) / n!,
  $ <ch2-eq-Neumann-estimate>
  其中
  $
    u(x) = integral_(-infinity)^(x) abs(p(y)) rm(d) y, quad v(x) = integral_(-infinity)^(x) abs(q(y)) rm(d) y.
  $
  事实上, 当 $Im(specvar) >= 0$ 且 $y < x$ 时 $abs(rm(e)^(2 rm(i) specvar (x - y))) <= 1$, 利用 $c_(0)^((1)) = 1$ 得
  $
    c_(1)^((2))(x, specvar) = integral_(-infinity)^(x) rm(e)^(2 rm(i) specvar (x - y)) p(y) rm(d) y, quad
    abs(c_(1)^((2))(x, specvar)) <= integral_(-infinity)^(x) abs(p(y)) rm(d) y = u(x),
  $
  以及
  $
    abs(c_(2)^((1))(x, specvar)) & <= integral_(-infinity)^(x) abs(q(y)) abs(c_(1)^((2))(y, specvar)) rm(d) y <= integral_(-infinity)^(x) v'(y) u(y) rm(d) y \
    & = u(x) v(x) - integral_(-infinity)^(x) u'(y) v(y) rm(d) y <= u(x) v(x),
  $
  进而可得
  $
    abs(c_(3)^((2))(x, specvar)) <= integral_(-infinity)^(x) abs(p) u(y) v(y) rm(d) y = 1 / 2 u^(2)(x) v(x) - integral_(-infinity)^(x) 1 / 2 u^(2)(y) v'(y) rm(d) y <= 1 / 2 u^(2)(x) v(x).
  $
  设 $n <= l$ 时 @ch2-eq-Neumann-estimate 成立, 下证当 $n = l + 1$ 时仍成立. 利用 @ch2-eq-Neumann-identity 得
  $
    abs(c_(2 l + 2)^((1))) & <= integral_(-infinity)^(x) abs(q(y)) (u^(l + 1)(y)) / (l + 1)! (v^(l)(y)) / l! rm(d) y <= (u^(l + 1)(x)) / (l + 1)! integral_(-infinity)^(x) v'(y) (v^(l)(y)) / l! rm(d) y = (u^(l + 1)(x)) / (l + 1)! (v^(l + 1)(x)) / (l + 1)!, \
    abs(c_(2 l + 3)^((2))) & <= integral_(-infinity)^(x) abs(p(y)) (u^(l + 1)(y)) / (l + 1)! (v^(l + 1)(y)) / (l + 1)! rm(d) y <= (v^(l + 1)(x)) / (l + 1)! integral_(-infinity)^(x) u'(y) (u^(l + 1)(y)) / (l + 1)! rm(d) y = (u^(l + 2)(x)) / (l + 2)! (v^(l + 1)(x)) / (l + 1)!.
  $ //这里需要仔细证明
  从而 @ch2-eq-Neumann-estimate 得证. 注意到 $abs(q(x)) = abs(p(x))$, 故 $v(x) = u(x)$, @ch2-eq-Neumann-estimate 可化简为
  $
    abs(c_(2 n + 1)^((2))) <= u^(2 n + 1) / (n! (n + 1)!), quad
    abs(c_(2 n)^((1))) <= u^(2 n) / (n! n!).
  $
  当 $q in L^(1)(RR)$ 时上述级数收敛, 故 Neumann 级数 @ch2-eq-Neumann-series 绝对且一致收敛. 此时 $[J_(-)]_(1)$ 在 $Im specvar > 0$ 上解析, 且在 $Im specvar >= 0$ 上连续.

  Step2. 解的唯一性: 设 $[tilde(J)_(-)]_(1)$ 为方程 @ch2-eq-Volterra-minus-1 的另一个解, 不妨记 $h = [J_(-)]_(1) - [tilde(J)_(-)]_(1)$, 则
  $
    h(x, specvar) = integral_(-infinity)^(x) mat(0, q; -q^(ast) rm(e)^(2 rm(i) specvar (x - y)), 0) h(y, specvar) rm(d) y.
  $
  取 $norm(h)(x) = max(abs(h_(1)(x)), abs(h_(2)(x)))$. 当 $Im specvar >= 0$ 时 $abs(rm(e)^(2 rm(i) specvar (x - y))) <= 1$ , 故
  $
    norm(h)(x) <= integral_(-infinity)^(x) abs(q) norm(h) rm(d) y.
  $
  由 Grönwall 不等式得 $h equiv 0$. 故 $[J_(-)]_(1)$ 为方程的唯一解.
]

由 @ch2-eq-Jost-determinant 可知 $J_(pm)$ 可逆, 且 $det J_(pm) = 1$, 故逆矩阵为其伴随阵:
$
  J_(pm)^(-1) = mat(J_(pm, 2 2), -J_(pm, 1 2); -J_(pm, 2 1), J_(pm, 1 1)) = ([J_(pm)^(-1)]^(1), [J_(pm)^(-1)]^(2))^(T).
$
基于 $J_(pm)$ 的解析性, 可得 $J_(-)^(-1)$ 的第一、二行分别在 $CC_(-), CC_(+)$ 上解析, $J_(+)^(-1)$ 的第一、二行分别在 $CC_(+), CC_(-)$ 上解析.
// 这里或许可以写为分行矩阵
// $
//   J_(-)^(-1) = mat(J_(-)^((1 1)), J_(-)^((1 2)); J_(-)^((2 1)), J_(-)^((2 2))) = (J_(-)^((1)), J_(-)^((2))), quad
//   J_(+)^(-1) = mat(J_(+)^((1 1)), J_(+)^((1 2)); J_(+)^((2 1)), J_(+)^((2 2))) = (J_(+)^((1)), J_(+)^((2)))
// $

由 @ch2-eq-Jost-scattering-relation 可得谱函数 $S(specvar)$ 的解析性,
$
  J_(+)^(-1) J_(-) = E^(-1) S(specvar) E = mat(s_(1 1)(specvar), rm(e)^(-2 rm(i) theta) s_(1 2)(specvar); rm(e)^(2 rm(i) theta) s_(2 1)(specvar), s_(2 2)(specvar))
  ==> s_(1 1)(specvar) = (J_(+)^(-1) J_(-))_(1 1), quad s_(2 2)(specvar) = (J_(+)^(-1) J_(-))_(2 2).
$
可见 $s_(1 1)(specvar)$ 在 $CC_(+)$ 解析, $s_(2 2)(specvar)$ 在 $CC_(-)$ 解析, $s_(1 2), s_(2 1)$ 在 $CC_(+), CC_(-)$ 均不解析, 但连续到边界.

=== 对称性

#theorem[
  如上构造的特征函数 $J_(pm)$ 与谱函数 $S(specvar)$ 具有如下对称性
  $
    J_(pm)^(dagger)(x, t, specvar^(ast)) = J_(pm)^(-1)(x, t, specvar), quad S^(dagger)(specvar^(ast)) = S^(-1)(specvar)
  $ <ch2-eq-Jost-symmetry>
]

#proof[
  由 @ch2-eq-Jost-x 有
  $
    J_(pm, x)(x, t, specvar) + rm(i) specvar [sigma_(3), J_(pm)(x, t, specvar)] = Q J_(pm)(x, t, specvar).
  $ <ch2-eq-Jost-x-derivative>
  将 $specvar$ 替换为 $specvar^(ast)$, 并取 Hermitian 转置. 由 $Q^(dagger) = -Q$ 则有
  $
    J_(pm, x)^(dagger)(x, t, specvar^(ast)) + rm(i) specvar [sigma_(3), J_(pm)^(dagger)(x, t, specvar^(ast))] = -J_(pm)^(dagger)(x, t, specvar^(ast)) Q.
  $
  另外对 $J_(pm) J_(pm)^(-1) = I$ 关于 $x$ 求偏导有
  $
    J_(pm, x) J_(pm)^(-1) + J_(pm) J_(pm, x)^(-1) = 0 ==> J_(pm, x)^(-1) = -J_(pm)^(-1) J_(pm, x) J_(pm)^(-1).
  $
  将 @ch2-eq-Jost-x-derivative 代入上式, 并利用 $J_(pm)^(-1) [sigma_(3), J_(pm)] J_(pm)^(-1) = -[sigma_(3), J_(pm)^(-1)]$, 得
  $
    J_(pm, x)^(-1) + rm(i) specvar [sigma_(3), J_(pm)^(-1)] = -J_(pm)^(-1) Q.
  $
  比较两式可知 $K = J_(pm)^(dagger)(specvar^(ast))$ 与 $K = J_(pm)^(-1)(specvar)$ 满足同一个一阶线性方程, 且有相同的渐近性
  $
    J_(pm)^(dagger)(x, t, specvar^(ast)), J_(pm)^(-1)(x, t, specvar) -> I, quad x -> pm infinity.
  $
  由 Volterra 积分的唯一性, 两者相等, 得到对称关系 $J_(pm)^(dagger)(x, t, specvar^(ast)) = J_(pm)^(-1)(x, t, specvar)$.

  接下来考虑 $S$ 的对称性. 由 @ch2-eq-Jost-scattering-relation 有 $S(specvar) = E J_(+)^(-1)(specvar) J_(-)(specvar) E^(-1)$.
  注意到 $E(specvar^(ast))^(dagger) = E(specvar)^(-1)$, 则有
  $
    S^(dagger)(specvar^(ast)) = (E(specvar^(ast)) J_(+)^(-1)(specvar^(ast)) J_(-)(specvar^(ast)) E(specvar^(ast))^(-1))^(dagger)
    = E(specvar) J_(-)(specvar)^(-1) J_(+)(specvar) E(specvar)^(-1)
    = (E(specvar) J_(+)^(-1)(specvar) J_(-)(specvar) E(specvar)^(-1))^(-1) = S^(-1)(specvar).
  $
  比较对应元素有
  $
    s_(1 1)^(ast)(specvar^(ast)) = s_(2 2)(specvar), quad s_(1 2)^(ast)(specvar^(ast)) = -s_(2 1)(specvar).
  $ <ch2-eq-scattering-symmetry>
]
// 2026-12-08 18:25 看到这里 待更新
== 相关的 RH 问题

=== 规范 RH 问题

基于第 #ref(<ch2-sec-analytic-symmetry>, supplement: none) 节的结论, 我们开始构造 RH 问题, 首先引入记号 $H_(1) = diag(1, 0), H_(2) = diag(0, 1)$,
并定义
$
  P^(+)(x, t, specvar) & = J_(-) H_(1) + J_(+) H_(2) = ([J_(-)]_(1), [J_(+)]_(2)), \
  P^(-)(x, t, specvar) & = H_(1) J_(-)^(-1) + H_(2) J_(+)^(-1) = ([J_(-)^(-1)]^(1), [J_(+)^(-1)]^(2))^(T).
$ <ch2-eq-RHP-P-definition>
因此由 $J_(pm), J_(pm)^(-1)$ 的解析性与渐近性, 直接可得 $P^(+)$ 在 $CC_(+)$ 上解析, $P^(-)$ 在 $CC_(-)$ 上解析, 且具有如下渐近性
$
  P^(+) -> I quad (specvar -> infinity, specvar in overline(CC)_(+)), quad P^(-) -> I quad (specvar -> infinity, specvar in overline(CC)_(-)).
$
由此可证明如下对称关系.

#theorem[
  $P^(+)(x, t, specvar), P^(-)(x, t, specvar)$ 具有如下对称性
  $
    (P^(+))^(dagger)(x, t, specvar^(ast)) = P^(-)(x, t, specvar)
  $ <ch2-eq-RHP-symmetry>
]

#proof[
  利用 @ch2-eq-Jost-symmetry 可得
  $
    (P^(+))^(dagger)(x, t, specvar^(ast)) & = (J_(-)(x, t, specvar^(ast)) H_(1) + J_(+)(x, t, specvar^(ast)) H_(2))^(dagger) = H_(1) J_(-)^(dagger)(specvar^(ast)) + H_(2) J_(+)^(dagger)(specvar^(ast)) \
    & = H_(1) J_(-)^(-1)(x, t, specvar) + H_(2) J_(+)^(-1)(x, t, specvar) = P^(-)(x, t, specvar),
  $
]

#definition[
  概括上面结果, 我们可以得到下面 RH 问题
  $
    P^(pm)(x, t, specvar) in C(CC_(pm))
  $ <ch2-eq-RHP-analytic>
  $
    P^(-) P^(+) = G(x, t, specvar), quad specvar in RR
  $ <ch2-eq-RHP-jump>
  $
    P^(pm) -> I quad specvar -> infinity
  $ <ch2-eq-RHP-normalization>
  其中跳跃矩阵为
  $
    G(x, t, specvar) = E^(-1) mat(1, -s_(1 2); s_(2 1), 1) E
  $ <ch2-eq-RHP-jump-matrix>
  进一步 NLS 方程的解 $q(x, t)$ 可由 RH 问题的解给出
  $
    q(x, t) = 2 rm(i) lim_(specvar -> infinity) (specvar P^(+))_(1 2) = 2 rm(i) (P_(1)^(+))_(1 2),
  $ <ch2-eq-potential-from-P>
  其中 $P^(+) = I + P_(1)^(+) / specvar + O(specvar^(-2))$.
]

#proof[
  只需证明跳跃关系与行列式. 由 @ch2-eq-Jost-scattering-relation 有 $J_(-) = J_(+) (hat(E)^(-1) S)$ 与 $J_(-)^(-1) = (hat(E)^(-1) S^(-1)) J_(+)^(-1)$ , 则
  $
    G & = P^(-) P^(+) = (H_(1) J_(-)^(-1) + H_(2) J_(+)^(-1)) (J_(-) H_(1) + J_(+) H_(2)) \
      & = [H_(1) (hat(E)^(-1) S^(-1)) + H_(2)] J_(+)^(-1) J_(+) [(hat(E)^(-1) S) H_(1) + H_(2)] \
      & = hat(E)^(-1) [(H_(1) S^(-1) + H_(2)) (S H_(1) + H_(2))] = E^(-1) mat(1, -s_(1 2)(specvar); s_(2 1)(specvar), 1) E,
  $
  再证行列式, 利用 $det J_(+) = 1$ 直接计算得
  $
    det P^(+) & = det(J_(-) H_(1) + J_(+) H_(2)) = det(J_(+) [(hat(E)^(-1) S) H_(1) + H_(2)]) \
              & = det J_(+) dot det(hat(E)^(-1) (S H_(1) + H_(2))) = det(S H_(1) + H_(2)) = s_(1 1)(specvar).
  $
  同理有 $det P^(-) = s_(2 2)(specvar)$.
]
// 2026-12-09 00:25 看到这里 待更新
=== RH 问题的可解性

下面假设不存在谱奇异, 即 $det P^(+)(specvar) != 0, (forall specvar in RR)$, 在此前提下分情况讨论 RH 问题 @ch2-eq-RHP-analytic - @ch2-eq-RHP-normalization 的解.

Case1. 如果
$
  det P^(pm)(specvar) != 0, quad forall specvar in CC_(pm),
$ <ch2-eq-RHP-regular>
则称 RH 问题 @ch2-eq-RHP-analytic - @ch2-eq-RHP-normalization 为正则的.将方程 @ch2-eq-RHP-jump 改写为
$
  (P^(+))^(-1) - P^(-) = (I - G) (P^(+))^(-1) := hat(G) (P^(+))^(-1),
$
由 Plemelj 公式可得
$
  (P^(+))^(-1)(specvar) = I + 1 / (2 pi rm(i)) integral_(-infinity)^(infinity) (hat(G)(s) (P^(+))^(-1)(s)) / (s - specvar) rm(d) s, quad specvar in CC_(+).
$ <ch2-eq-Plemelj-scalar>

Case2. 如果条件 @ch2-eq-RHP-regular 不满足, 则称 RH 问题为非正则的. 假设 $det P^(pm)$ 在某些离散的点处为零, 由谱函数对称性 @ch2-eq-scattering-symmetry 有
$
  det P^(+)(specvar) = s_(1 1)(specvar) = s_(2 2)^(ast)(specvar^(ast)) = det P^(-)(specvar^(ast)),
$
故
$
  det P^(+)(specvar) = 0 <==> det P^(-)(specvar^(ast)) = 0.
$
因此 $det P^(+)(specvar)$ 与 $det P^(-)(specvar)$ 有相同的零点个数, 且彼此共轭. 即若设 $specvar_(j) (j = 1, 2, dots.c, N)$ 为 $det P^(+)(specvar)$ 在 $CC_(+)$ 上的单零点, 则 $specvar_(j)^(ast) (j = 1, 2, dots.c, N)$ 为 $det P^(-)(specvar)$ 在 $CC_(-)$ 上的单零点.

由于 $det P^(+)(specvar_(j)) = det P^(-)(specvar_(j)^(ast)) = 0$, 取 $v_(j)$ 为 $P^(+)(specvar_(j))$ 的列零向量, 并记 $overline(v)_(j)$ 为 $P^(-)(overline(specvar)_(j))$ 的行零向量, 则有:
$
  P^(+)(specvar_(j)) v_(j)(specvar_(j)) = 0, quad overline(v)_(j)(overline(specvar)_(j)) P^(-)(overline(specvar)_(j)) = 0.
$ <ch2-eq-RHP-singular>
对上面第一个等式取 Hermitian 转置, 再由对称性 @ch2-eq-RHP-symmetry 有 $(P^(+))^(dagger)(specvar_(j)) = P^(-)(specvar_(j)^(ast))$, 即得
$
  v_(j)^(dagger)(specvar_(j)) P^(-)(specvar_(j)^(ast)) = 0,
$
比较可得 $overline(v)_(j)(overline(specvar)_(j)) = v_(j)^(dagger)(specvar_(j))$, 其中  $overline(specvar)_(j) = specvar_(j)^(ast)$.

非正则 RH 问题 @ch2-eq-RHP-analytic - @ch2-eq-RHP-normalization 的解可由下面定理给出.

#theorem[Zakharov, Shabat, 1979][
  带有零点结构 @ch2-eq-RHP-singular 的非正则 RH 问题 @ch2-eq-RHP-analytic - @ch2-eq-RHP-normalization 可分解为
  $
    P^(+)(specvar) = hat(P)^(+)(specvar) Gamma(specvar), quad P^(-)(specvar) = Gamma^(-1)(specvar) hat(P)^(-)(specvar)
  $ <ch2-eq-RHP-decomposition>
  其中
  $
    Gamma(specvar) = I + sum_(k, j = 1)^(N) (v_(k) (M^(-1))_(k j) overline(v)_(j)) / (specvar - specvar_(j)^(ast)), quad
    Gamma^(-1)(specvar) = I - sum_(k, j = 1)^(N) (v_(k) (M^(-1))_(k j) overline(v)_(j)) / (specvar - specvar_(k)),
  $ <ch2-eq-Gamma>
  这里 $M$ 为 $N times N$ 矩阵, 其 $(k, j)$ 元素由下式给定
  $
    M_(k j) = (overline(v)_(k) v_(j)) / (specvar_(k)^(ast) - specvar_(j)), quad k, j = 1, 2, dots.c, N, quad
    det Gamma(specvar) = prod_(k = 1)^(N) (specvar - specvar_(k)) / (specvar - specvar_(k)^(ast)).
  $ <ch2-eq-Gamma-determinant>
  而 $hat(P)^(pm)$ 为正则 RH 问题的唯一解, 且
  + $hat(P)^(pm)$ 在 $CC_(pm)$ 上解析, 在 $CC_(pm)$ 内可逆,
  + $hat(P)^(-) hat(P)^(+) = Gamma(specvar) G(specvar) Gamma^(-1)(specvar), quad specvar in RR$,
  + $hat(P)^(pm)(specvar) -> I, quad specvar -> infinity, quad (specvar in CC_(pm))$.
] <ch2-thm-rhp-regularization>

#proof[
  由 $overline(v)_(j) = v_(j)^(dagger)$, 则 $-rm(i) M$ 是 $L^(2)(0, infinity)$ 中线性无关函数组 $rm(e)^(rm(i) specvar_(j) s) v_(j)$ 的 Gram 矩阵, 故 $M$ 可逆. 记 @ch2-eq-Gamma 中两式的留数向量为
  $
    xi_(j) = sum_(k = 1)^(N) v_(k) (M^(-1))_(k j), quad
    rho_(k) = sum_(j = 1)^(N) (M^(-1))_(k j) overline(v)_(j),
  $
  并将 @ch2-eq-Gamma 第二式暂记为 $tilde(Gamma)(specvar)$, 则
  $
    Gamma(specvar) = I + sum_(j = 1)^(N) (xi_(j) overline(v)_(j)) / (specvar - specvar_(j)^(ast)), quad
    tilde(Gamma)(specvar) = I - sum_(k = 1)^(N) (v_(k) rho_(k)) / (specvar - specvar_(k)).
  $

  Step1. [零点结构与互逆性]. 由 $M_(j l) = (overline(v)_(j) v_(l)) / (specvar_(j)^(ast) - specvar_(l))$ 得 $(overline(v)_(j) v_(l)) / (specvar_(l) - specvar_(j)^(ast)) = -M_(j l)$, 故 $forall l = 1, dots.c, N$,
  $
    Gamma(specvar_(l)) v_(l) & = v_(l) - sum_(k, j = 1)^(N) v_(k) (M^(-1))_(k j) M_(j l) = v_(l) - v_(l) = 0, \
    overline(v)_(l) tilde(Gamma)(specvar_(l)^(ast)) & = overline(v)_(l) - sum_(k, j = 1)^(N) M_(l k) (M^(-1))_(k j) overline(v)_(j) = overline(v)_(l) - overline(v)_(l) = 0.
  $
  因 $Gamma$ 与 $tilde(Gamma)$ 的极点分别位于 $CC_(-)$ 与 $CC_(+)$, $Gamma tilde(Gamma)$ 仅在 $specvar_(l), specvar_(l)^(ast)$ 处可能有简单极点, 其留数为
  $
    limits(Res)_(specvar = specvar_(l)) (Gamma tilde(Gamma)) = -Gamma(specvar_(l)) v_(l) rho_(l) = 0, quad
    limits(Res)_(specvar = specvar_(l)^(ast)) (Gamma tilde(Gamma)) = xi_(l) overline(v)_(l) tilde(Gamma)(specvar_(l)^(ast)) = 0.
  $
  故 $Gamma tilde(Gamma)$ 延拓为整函数, 又当 $specvar -> infinity$ 时 $Gamma tilde(Gamma) -> I$, 由 Liouville 定理得 $Gamma(specvar) tilde(Gamma)(specvar) equiv I$, 即 $tilde(Gamma) = Gamma^(-1)$.

  Step2. [计算 $det Gamma$]. 因 $Gamma$ 在 $specvar_(l)^(ast)$ 处的留数 $xi_(l) overline(v)_(l)$ 秩至多为 $1$, 故 $det Gamma$ 在该处至多有一阶极点. 同理 $det Gamma^(-1)$ 的极点只能位于 $specvar_(l)$, 且至多为一阶. 由 $det Gamma dot det Gamma^(-1) equiv 1$ 与 $det Gamma(specvar_(l)) = 0$, 则 $det Gamma$ 的零点恰为 $specvar_(l)$, 且均为简单零点. 令
  $
    h(specvar) = det Gamma(specvar) prod_(l = 1)^(N) (specvar - specvar_(l)^(ast)) / (specvar - specvar_(l)),
  $
  则 $h(specvar)$ 的可能极点均可去, 且当 $specvar -> infinity$ 时 $h(specvar) -> 1$. 由 Liouville 定理得 $h(specvar) equiv 1$, 即得 @ch2-eq-Gamma-determinant.

  Step3. [极点消去与可逆性]. 令 $hat(P)^(+) = P^(+) Gamma^(-1)$, $hat(P)^(-) = Gamma P^(-)$. 由 @ch2-eq-RHP-singular,
  $
    limits(Res)_(specvar = specvar_(l)) hat(P)^(+) = -P^(+)(specvar_(l)) v_(l) rho_(l) = 0, quad
    limits(Res)_(specvar = specvar_(l)^(ast)) hat(P)^(-) = xi_(l) overline(v)_(l) P^(-)(specvar_(l)^(ast)) = 0,
  $
  故 $hat(P)^(pm)$ 在 $CC_(pm)$ 上解析. 再由 $det P^(+) = s_(1 1)$ 与 @ch2-eq-Gamma-determinant,
  $
    det hat(P)^(+)(specvar) = s_(1 1)(specvar) prod_(l = 1)^(N) (specvar - specvar_(l)^(ast)) / (specvar - specvar_(l)).
  $
  因 $specvar_(l) in CC_(+)$ 为 $s_(1 1)$ 的简单零点且 $specvar_(l) - specvar_(l)^(ast) = 2 rm(i) Im specvar_(l) != 0$, 取极限得
  $
    det hat(P)^(+)(specvar_(l)) = s'_(1 1)(specvar_(l)) (specvar_(l) - specvar_(l)^(ast)) prod_(k != l) (specvar_(l) - specvar_(k)^(ast)) / (specvar_(l) - specvar_(k)) != 0,
  $
  故 $det hat(P)^(+)$ 在 $CC_(+)$ 内无零点, $hat(P)^(+)$ 在 $CC_(+)$ 内可逆. 同理 $det hat(P)^(-)(specvar) = s_(2 2)(specvar) prod_(l = 1)^(N) (specvar - specvar_(l)) / (specvar - specvar_(l)^(ast))$ 在 $CC_(-)$ 内无零点, $hat(P)^(-)$ 在 $CC_(-)$ 内可逆.

  最后, 由 $P^(-) P^(+) = G$ 与 $Gamma Gamma^(-1) = I$ 得
  $
    hat(P)^(-) hat(P)^(+) = Gamma P^(-) P^(+) Gamma^(-1) = Gamma G Gamma^(-1), quad specvar in RR,
  $
  且 $specvar -> infinity$ 时 $hat(P)^(pm) -> I$. 由正则 RH 问题的标准拼接论证得唯一性.
]

== NLS 方程的 $N$ 孤子解

=== 矩阵向量解的时空演化

对方程 @ch2-eq-RHP-singular 第一个式子两边分别对 $x, t$ 求导, 可得
$
  P_(x)^(+) v_(j) + P^(+) v_(j, x) = 0, quad P_(t)^(+) v_(j) + P^(+) v_(j, t) = 0.
$ <ch2-eq-kernel-evolution>
利用 $P^(+)$ 的定义与 Lax 对 @ch2-eq-Jost-x, @ch2-eq-Jost-t 可得
$
  P_(x)^(+) & = J_(+, x) H_(2) + J_(-, x) H_(1) = (-rm(i) specvar [sigma_(3), J_(+)] + Q J_(+)) H_(2) + (-rm(i) specvar [sigma_(3), J_(-)] + Q J_(-)) H_(1) \
  & = -rm(i) specvar [sigma_(3), P^(+)] + Q P^(+),
$ <ch2-eq-RHP-P-plus-x>
同理有
$
  P_(t)^(+) = -2 rm(i) specvar^(2) [sigma_(3), P^(+)] + R P^(+).
$ <ch2-eq-RHP-P-plus-t>
将 @ch2-eq-RHP-P-plus-x, @ch2-eq-RHP-P-plus-t 代入 @ch2-eq-kernel-evolution, 在 $specvar = specvar_(j)$ 处利用 $P^(+) v_(j) = 0$ 得
$
  (-rm(i) specvar_(j) [sigma_(3), P^(+)] + Q P^(+)) v_(j) + P^(+) v_(j, x) = 0 ==> rm(i) specvar_(j) P^(+) sigma_(3) v_(j) + P^(+) v_(j, x) = 0 ==> P^(+) (v_(j, x) + rm(i) specvar_(j) sigma_(3) v_(j)) = 0,
$
同理有 $P^(+) (v_(j, t) + 2 rm(i) specvar_(j)^(2) sigma_(3) v_(j)) = 0$, 故
$
  cases(
    v_(j, x) + rm(i) specvar_(j) sigma_(3) v_(j) & = 0,
    v_(j, t) + 2 rm(i) specvar_(j)^(2) sigma_(3) v_(j) & = 0
  ) ==> v_(j) = rm(e)^(-rm(i) theta(specvar_(j)) sigma_(3)) v_(j, 0), quad theta(specvar_(j)) = specvar_(j) x + 2 specvar_(j)^(2) t,
$
其中 $v_(j, 0)$ 为 2 维常向量, 从而 $overline(v)_(j) = v_(j, 0)^(dagger) rm(e)^(rm(i) theta(specvar_(j)^(ast)) sigma_(3))$.

=== $N$ 孤子解公式

取无反射势 $s_(1 2) = s_(2 1) = 0$. 此时 $G = I$, 由 @ch2-thm-rhp-regularization 的唯一性得 $hat(P)^(pm) = I$, 故 $P^(+) = Gamma$. 将 @ch2-eq-Gamma 在无穷远点展开得
$
  Gamma(specvar) = I + P_(1)^(+) / specvar + O(specvar^(-2)),
$ <ch2-eq-Gamma-asymptotic>
其中
$
  P_(1)^(+) = sum_(k, j = 1)^(N) v_(k) (M^(-1))_(k j) overline(v)_(j).
$ <ch2-eq-RHP-P1>

取 $v_(j, 0) = (c_(j), 1)^(T)$, 简记 $theta_(j) := theta(specvar_(j))$. 按谱点顺序将 $v_(j)$ 的第 $m$ 个分量排列成列向量
$
  v^(m) = ((v_(1))_(m), dots.c, (v_(N))_(m))^(T), quad m = 1, 2.
$
由上一节的时空演化得
$
  (v^(1))_(j) = c_(j) rm(e)^(-rm(i) theta_(j)), quad
  (v^(2))_(j) = rm(e)^(rm(i) theta_(j)).
$
从而
$
  M_(k j) =
  (c_(k)^(ast) c_(j) rm(e)^(rm(i) (theta_(k)^(ast) - theta_(j)))
  + rm(e)^(-rm(i) (theta_(k)^(ast) - theta_(j))))
  / (specvar_(k)^(ast) - specvar_(j)).
$
由 @ch2-eq-potential-from-P 得
$
  q(x, t) & = 2 rm(i) (P_(1)^(+))_(1 2) \
          & = 2 rm(i) sum_(k, j = 1)^(N) (v^(1))_(k) (M^(-1))_(k j) (v^(2))_(j)^(ast) \
          & = 2 rm(i) (v^(1))^(T) M^(-1) (v^(2))^(ast).
$ <ch2-eq-NLS-soliton>

令 $F = mat(0, (v^(1))^(T); (v^(2))^(ast), M)$. 由 Schur 补公式,
$
  det F = -det M dot (v^(1))^(T) M^(-1) (v^(2))^(ast).
$ <ch2-eq-soliton-bordered-determinant>
因此
$
  q(x, t) = -2 rm(i) (det F) / (det M).
$ <ch2-eq-soliton-determinant>
