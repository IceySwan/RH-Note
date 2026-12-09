#import "/styles/lib.typ": *
// #import "/figures/ch3-reduction-pairing.typ": ch3-reduction-pairing

= 利用 RH 对称性求解非局部 NLS 方程

本章节我们考虑非局部 NLS 方程的三种逆问题, 主要参考杨建科老师的文章 @YANG2019328. 在正式开始之前, 先介绍耦合方程 (coupled equations) 和非局部方程 (nonlocal equations) 的定义.

#definition[耦合方程][
  若一系统由两个或多个相互依赖的场函数组成, 例如
  $
    rm(i) q_(t) + q_(x x) - 2 q^(2) r = 0, quad rm(i) r_(t) - r_(x x) + 2 q r^(2) = 0,
  $ <ch3-eq-coupled-NLS>
  其中 $q(x, t)$ 与 $r(x, t)$ 为彼此耦合的复函数, 则称该系统为一组耦合方程.
]

#definition[非局部方程][
  若方程中某个场函数在空间或时间反演后仍与原场发生耦合, 如 $r(x, t) = sigma q(epsilon_(1) x, epsilon_(2) t)$ 或 $sigma q^(ast)(epsilon_(1) x, epsilon_(2) t)$, 其中 $epsilon_(i) = pm 1$, 且不同时为 $1$, $sigma = pm 1$, 则所得单个方程称为非局部方程.
]

== 非局部 NLS 方程及其约化

考虑耦合 NLS 方程 @ch3-eq-coupled-NLS, 其中 $r(x, t)$ 为 $q(x, t)$ 的某种约化形式. 由零曲率方程可得如下四种约化,
$
  r(x, t) = -q^(ast)(x, t),
$ <ch3-eq-reduction-local>
$
  r(x, t) = -q^(ast)(-x, t),
$ <ch3-eq-reduction-reverse-x>
$
  r(x, t) = -q(x, -t),
$ <ch3-eq-reduction-reverse-t>
$
  r(x, t) = -q(-x, -t).
$ <ch3-eq-reduction-reverse-xt>
分别代入上述约化, 得到局部 NLS 方程
$
  rm(i) q_(t)(x, t) + q_(x x)(x, t) + 2 q^(2)(x, t) q^(ast)(x, t) = 0,
$ <ch3-eq-NLS-local>
逆空间 NLS 方程
$
  rm(i) q_(t)(x, t) + q_(x x)(x, t) + 2 q^(2)(x, t) q^(ast)(-x, t) = 0,
$ <ch3-eq-NLS-reverse-x>
逆时间 NLS 方程
$
  rm(i) q_(t)(x, t) + q_(x x)(x, t) + 2 q^(2)(x, t) q(x, -t) = 0,
$ <ch3-eq-NLS-reverse-t>
和逆时空 NLS 方程
$
  rm(i) q_(t)(x, t) + q_(x x)(x, t) + 2 q^(2)(x, t) q(-x, -t) = 0.
$ <ch3-eq-NLS-reverse-xt>

#remark[
  约化 @ch3-eq-reduction-reverse-t - @ch3-eq-reduction-reverse-xt 与所得方程 @ch3-eq-NLS-reverse-t - @ch3-eq-NLS-reverse-xt 均不含复共轭; 含共轭的逆时间方程 $r = -q^(ast)(x, -t)$ 对应 Hermitian 转置对称性, 特征值配对不同, 本章不予讨论.
]

== 耦合 NLS 方程的 N 孤子解

推导逆空间、逆时间与逆时空 NLS 方程 @ch3-eq-NLS-reverse-x - @ch3-eq-NLS-reverse-xt 的 $N$ 孤子解的基本思路如下: 先由 RH 方法给出耦合 NLS 方程 @ch3-eq-coupled-NLS 的 $N$ 孤子解, 再对 Lax 对施加相应约化条件. 耦合 NLS 方程 @ch3-eq-coupled-NLS 的 Lax 对为
$
  J_(x) & = U J = -rm(i) specvar sigma_(3) J + Q J, \
  J_(t) & = V J = -2 rm(i) specvar^(2) sigma_(3) J + 2 specvar Q J + R J,
$ <ch3-eq-Lax>
其中
$
  Q = mat(0, q(x, t); r(x, t), 0), quad R = -rm(i) (Q^(2) + Q_(x)) sigma_(3).
$ <ch3-eq-Lax-coefficients>

#remark[
  零曲率条件 $U_(t) - V_(x) + [U, V] = 0$ 的 $specvar^(0)$ 项即 $Q_(t) - R_(x) + [Q, R] = 0$, 等价于 @ch3-eq-coupled-NLS. 若将 @ch3-eq-Lax 中的 $specvar$ 换为 $-specvar$, 则 $U = rm(i) specvar sigma_(3) + Q$, 且 $V$ 中 $2 specvar Q$ 换为 $-2 specvar Q$; 本章取 $-rm(i) specvar sigma_(3)$ 以与第 2 章保持一致.
]

利用 RH 方法, 耦合 NLS 方程 @ch3-eq-coupled-NLS 的 $N$ 孤子解可显式写为
$
  q(x, t) = -2 rm(i) (det F) / (det cal(M)), quad r(x, t) = 2 rm(i) (det G) / (det cal(M)),
$ <ch3-eq-NLS-coupled-soliton>
其中 $cal(M)$ 为 $N times N$ 矩阵, $F, G$ 为 $(N + 1) times (N + 1)$ 矩阵. 记 $Lambda = sigma_(3)$, 矩阵 $cal(M)$ 的元素为
$
  cal(M)_(j k) = (overline(v)_(j) v_(k)) / (overline(specvar)_(j) - specvar_(k)), quad v_(k)(x, t) = rm(e)^(theta_(k) Lambda) v_(k 0), quad overline(v)_(k)(x, t) = overline(v)_(k 0) rm(e)^(overline(theta)_(k) Lambda),
$ <ch3-eq-RH-matrix-elements>
其中 $specvar_(k) in CC_(+)$, $overline(specvar)_(k) in CC_(-)$ 为特征值, $v_(k 0) = (a_(k), b_(k))^(T)$, $overline(v)_(k 0) = (overline(a)_(k), overline(b)_(k))$ 为对应的特征向量. 记
$
  theta_(k) = -rm(i) specvar_(k) x - 2 rm(i) specvar_(k)^(2) t, quad overline(theta)_(k) = rm(i) overline(specvar)_(k) x + 2 rm(i) overline(specvar)_(k)^(2) t,
$ <ch3-eq-soliton-phase>
则
$
  F = mat(
    0, a_(1) rm(e)^(theta_(1)), dots.c, a_(N) rm(e)^(theta_(N));
    overline(b)_(1) rm(e)^(-overline(theta)_(1)), cal(M)_(1 1), dots.c, cal(M)_(1 N);
    dots.v, dots.v, dots.down, dots.v;
    overline(b)_(N) rm(e)^(-overline(theta)_(N)), cal(M)_(N 1), dots.c, cal(M)_(N N),
  ),
  quad
  G = mat(
    0, b_(1) rm(e)^(-theta_(1)), dots.c, b_(N) rm(e)^(-theta_(N));
    overline(a)_(1) rm(e)^(overline(theta)_(1)), cal(M)_(1 1), dots.c, cal(M)_(1 N);
    dots.v, dots.v, dots.down, dots.v;
    overline(a)_(N) rm(e)^(overline(theta)_(N)), cal(M)_(N 1), dots.c, cal(M)_(N N),
  ).
$ <ch3-eq-soliton-determinants>

== 非局部 NLS 方程的对称关系

我们首先给出逆空间 NLS 方程 @ch3-eq-NLS-reverse-x 和逆时间 NLS 方程 @ch3-eq-NLS-reverse-t 的散射数据的对称关系. 逆时空 NLS 方程 @ch3-eq-NLS-reverse-xt 的散射数据的对称关系可以用类似的方法得到.

=== 逆空间 NLS 方程

#theorem[
  对于逆空间方程 @ch3-eq-NLS-reverse-x, 若 $specvar$ 是一个特征值, 则 $-specvar^(ast)$ 也是一个特征值. 因此, 非纯虚特征值成对出现, 即 $(specvar, -specvar^(ast))$, 且它们位于复平面的同一半平面上. 特征向量的对称关系如下:
  + 若 $(specvar_(k), hat(specvar)_(k)) in CC_(+)$, 则 $hat(specvar)_(k) = -specvar_(k)^(ast)$, 它们的列特征向量满足关系 $hat(v)_(k 0) = sigma_(1) v_(k 0)^(ast)$.
  + 若 $specvar_(k) in rm(i) RR_(+)$, 其特征向量为 $v_(k 0) = (1, rm(e)^(rm(i) theta_(k)))^(T)$, 其中 $theta_(k)$ 为实常数.
  + 若 $(overline(specvar)_(k), hat(overline(specvar))_(k)) in CC_(-)$, 则 $hat(overline(specvar))_(k) = -overline(specvar)_(k)^(ast)$, 它们的行特征向量满足关系 $hat(overline(v))_(k 0) = overline(v)_(k 0)^(ast) sigma_(1)$.
  + 若 $overline(specvar)_(k) in rm(i) RR_(-)$, 其特征向量为 $overline(v)_(k 0) = (1, rm(e)^(rm(i) overline(theta)_(k)))$, 其中 $overline(theta)_(k)$ 为实常数.
] <ch3-thm-NLS-inverse-x>

作为对比, 局部 NLS 方程 @ch3-eq-NLS-local 在约化 @ch3-eq-reduction-local 下满足 $overline(specvar)_(k) = specvar_(k)^(ast)$, $overline(v)_(k 0) = v_(k 0)^(dagger)$. 可见非局部与局部 NLS 方程的对称关系不同: 对逆空间和逆时空 NLS 方程, 上下半平面的特征值相互独立, 从而允许新的特征值配置与多孤子形态.

在证明 @ch3-thm-NLS-inverse-x 之前, 先建立离散散射数据 ${specvar_(k), overline(specvar)_(k), a_(k), b_(k), overline(a)_(k), overline(b)_(k)}$ ($1 <= k <= N$) 与空间谱问题及其伴随行问题的联系:
$
  J_(x) = -rm(i) specvar sigma_(3) J + Q_(0) J,
$ <ch3-eq-eigenvalue-problem>
$
  K_(x) = rm(i) specvar K sigma_(3) - K Q_(0),
$ <ch3-eq-eigenvalue-adjoint>
其中 $Q_(0)(x) = Q(x, 0)$ 为 $t = 0$ 时刻的势矩阵, $J$ 为列向量, $K$ 为行向量.

#remark[
  这里取 $Q_(0)(x) = Q(x, 0)$ 是因为在空间谱问题中时间 $t$ 为固定参数; 亦可用时间谱问题 $R_(0)(t) = R(0, t)$ 求解, 但过程更繁琐.
]

对原谱问题 @ch3-eq-eigenvalue-problem 的离散特征值 $specvar_(k) in CC_(+)$, 其离散特征函数 $J_(k)$ 具有渐近行为
$
  J_(k)(x) -> mat(a_(k) rm(e)^(-rm(i) specvar_(k) x); 0), quad x -> -infinity, quad J_(k)(x) -> mat(0; -b_(k) rm(e)^(rm(i) specvar_(k) x)), quad x -> +infinity.
$ <ch3-eq-eigenfunction-asymptotic>
类似地, 伴随问题 @ch3-eq-eigenvalue-adjoint 的离散特征值 $overline(specvar)_(k) in CC_(-)$ 对应的行特征函数 $K_(k)$ 满足
$
  K_(k)(x) -> mat(overline(a)_(k) rm(e)^(rm(i) overline(specvar)_(k) x), 0), quad x -> -infinity, quad K_(k)(x) -> mat(0, -overline(b)_(k) rm(e)^(-rm(i) overline(specvar)_(k) x)), quad x -> +infinity.
$ <ch3-eq-eigenfunction-adjoint-asymptotic>

#proof[
  在约化 @ch3-eq-reduction-reverse-x 下, 势矩阵为
  $
    Q_(0)(x) = mat(0, q(x, 0); -q^(ast)(-x, 0), 0),
  $
  直接验证得 $Q_(0)^(ast)(-x) = -sigma_(1) Q_(0)(x) sigma_(1)$ (其中 $sigma_(1)^(-1) = sigma_(1)$). 对任意 $alpha in CC$, 令 $hat(J)(x) = alpha sigma_(1) J^(ast)(-x)$. 对 @ch3-eq-eigenvalue-problem 令 $x -> -x$ 并取复共轭, 结合链式法则与 $sigma_(1) sigma_(3) = -sigma_(3) sigma_(1)$, 得
  $
    hat(J)_(x)(x) & = -alpha sigma_(1) (J_(x))^(ast)(-x) = -alpha sigma_(1) [ rm(i) specvar^(ast) sigma_(3) + Q_(0)^(ast)(-x) ] J^(ast)(-x) \
    & = [ rm(i) specvar^(ast) sigma_(3) + Q_(0)(x) ] (alpha sigma_(1) J^(ast)(-x)) = [ -rm(i) (-specvar^(ast)) sigma_(3) + Q_(0)(x) ] hat(J)(x).
  $
  于是
  $
    hat(J)_(x) = -rm(i) hat(specvar) sigma_(3) hat(J) + Q_(0) hat(J), quad hat(specvar) = -specvar^(ast), quad hat(J)(x) = alpha sigma_(1) J^(ast)(-x), quad forall alpha in CC.
  $ <ch3-eq-symmetry-reverse-x>
  因此若 $specvar_(k) in CC_(+)$ 是 @ch3-eq-eigenvalue-problem 的特征值, 则 $hat(specvar)_(k) = -specvar_(k)^(ast) in CC_(+)$ 也是特征值. 将 $(hat(J)_(k), hat(specvar)_(k))$ 代入 @ch3-eq-eigenfunction-asymptotic, 当 $x -> -infinity$ 时
  $
    hat(J)_(k)(x) -> mat(hat(a)_(k) rm(e)^(-rm(i) hat(specvar)_(k) x); 0), quad alpha sigma_(1) J_(k)^(ast)(-x) -> mat(-alpha b_(k)^(ast) rm(e)^(rm(i) specvar_(k)^(ast) x); 0),
  $
  由 $hat(specvar)_(k) = -specvar_(k)^(ast)$ 得 $hat(a)_(k) = -alpha b_(k)^(ast)$; 同理当 $x -> +infinity$ 时得 $-hat(b)_(k) = alpha a_(k)^(ast)$, 故
  $
    hat(v)_(k 0) = -alpha sigma_(1) v_(k 0)^(ast) = mat(-alpha b_(k)^(ast); -alpha a_(k)^(ast)).
  $ <ch3-eq-eigenvector-symmetry>

  若 $Re(specvar_(k)) != 0$, 则 $hat(specvar)_(k) = -specvar_(k)^(ast) != specvar_(k)$. 在 @ch3-eq-NLS-coupled-soliton 中, 将 $v_(k), overline(v)_(k)$ 分别乘以非零常数 $c_(k), overline(c)_(k)$ 时, $det F, det G, det cal(M)$ 同乘因子 $(prod_(k) c_(k)) (prod_(k) overline(c)_(k))$, 故 $q, r$ 不变. 因此可吸收常数 $-alpha$ (取 $-alpha = 1$), 得 $hat(v)_(k 0) = sigma_(1) v_(k 0)^(ast)$.

  若 $Re(specvar_(k)) = 0$, 则 $hat(specvar)_(k) = specvar_(k)$, 从而 $hat(v)_(k 0)$ 与 $v_(k 0)$ 线性相关; 由 @ch3-eq-eigenvector-symmetry 得 $v_(k 0) = -alpha sigma_(1) v_(k 0)^(ast)$. 归一化令 $v_(k 0) = (1, b_(k))^(T)$, 比较两分量得 $1 = -alpha b_(k)^(ast)$ 与 $b_(k) = -alpha$, 故 $abs(alpha)^(2) = 1$, 即 $abs(alpha) = 1$. 记 $-alpha = rm(e)^(rm(i) theta_(k))$ ($theta_(k) in RR$), 即得 $v_(k 0) = (1, rm(e)^(rm(i) theta_(k)))^(T)$.

  对 $overline(specvar)_(k) in CC_(-)$, 在伴随问题 @ch3-eq-eigenvalue-adjoint 中取 $hat(K)(x) = alpha K^(ast)(-x) sigma_(1)$ 作相同推导, 得 $hat(overline(v))_(k 0) = overline(v)_(k 0)^(ast) sigma_(1)$ 及纯虚情形结论.
]

#remark[
  对逆空间方程, 由 $Q_(0)^(dagger)(-x) = -Q_(0)(x)$ 对 @ch3-eq-eigenvalue-problem 取 Hermitian 转置并右乘 $sigma_(3)$, 可得行向量 $K(x) = J^(dagger)(-x) sigma_(3)$ 满足伴随方程 @ch3-eq-eigenvalue-adjoint, 其谱参数为 $-specvar^(ast)$. 当 $specvar in CC_(+)$ 时 $-specvar^(ast)$ 仍位于 $CC_(+)$ 而非 $CC_(-)$, 因此 Hermitian 转置无法直接联系上下半平面的离散谱数据, 两半平面谱点仍相互独立.
]

=== 逆时间 NLS 方程

#theorem[
  对于逆时间 NLS 方程 @ch3-eq-NLS-reverse-t, 若 $specvar_(k) in CC_(+)$ 是原谱问题 @ch3-eq-eigenvalue-problem 的特征值, 则 $overline(specvar)_(k) = -specvar_(k) in CC_(-)$ 也是伴随谱问题 @ch3-eq-eigenvalue-adjoint 的特征值. 因此特征值总是成对出现, 且分别位于复平面的相对半平面上, 即 $(specvar_(k), -specvar_(k))$. 它们对应的特征向量满足 $overline(v)_(k 0) = v_(k 0)^(T)$.
] <ch3-thm-NLS-inverse-t>

#proof[
  在约化 @ch3-eq-reduction-reverse-t 下, 势矩阵为
  $
    Q_(0)(x) = mat(0, q(x, 0); -q(x, 0), 0),
  $
  满足 $Q_(0)^(T)(x) = -Q_(0)(x)$. 对 @ch3-eq-eigenvalue-problem 取转置并令 $K = J^(T)$ (行向量), 得
  $
    K_(x) = -rm(i) specvar K sigma_(3) + K Q_(0)^(T) = rm(i) (-specvar) K sigma_(3) - K Q_(0).
  $ <ch3-eq-reverse-t-adjoint>
  与伴随方程 @ch3-eq-eigenvalue-adjoint 对照可知, $(overline(specvar)_(k), K_(k)) = (-specvar_(k), J_(k)^(T))$ 是伴随问题的离散特征对, 且 $specvar_(k) in CC_(+) ==> overline(specvar)_(k) = -specvar_(k) in CC_(-)$.

  将 $overline(specvar)_(k) = -specvar_(k)$ 代入 @ch3-eq-eigenfunction-adjoint-asymptotic, 与 @ch3-eq-eigenfunction-asymptotic 转置后的两端渐近式逐分量比较, 即得 $overline(a)_(k) = a_(k)$, $overline(b)_(k) = b_(k)$, 故 $overline(v)_(k 0) = v_(k 0)^(T)$.
]

=== 逆时空 NLS 方程

#theorem[
  对于逆时空 NLS 方程 @ch3-eq-NLS-reverse-xt, 特征值 $specvar$ 可以位于 $CC_(+)$ 的任意位置, 而特征值 $overline(specvar)_(k)$ 可以位于 $CC_(-)$ 的任意位置. 然而, 它们的特征向量必须具有以下形式
  $
    v_(k 0) = (1, omega_(k))^(T), quad overline(v)_(k 0) = (1, overline(omega)_(k)),
  $
  其中 $omega_(k) = plus.minus 1, overline(omega)_(k) = plus.minus 1$.
] <ch3-thm-NLS-inverse-xt>

#proof[
  在约化 @ch3-eq-reduction-reverse-xt 下, 势矩阵为
  $
    Q_(0)(x) = mat(0, q(x, 0); -q(-x, 0), 0),
  $
  满足 $Q_(0)(-x) = -sigma_(1) Q_(0)(x) sigma_(1)$. 令 $hat(J)(x) = sigma_(1) J(-x)$, 对 @ch3-eq-eigenvalue-problem 令 $x -> -x$ 并利用链式法则与 $sigma_(1) sigma_(3) = -sigma_(3) sigma_(1)$, 得
  $
    hat(J)_(x)(x) & = -sigma_(1) J_(x)(-x) = -sigma_(1) [ -rm(i) specvar sigma_(3) + Q_(0)(-x) ] J(-x) \
    & = [ -rm(i) specvar sigma_(3) + Q_(0)(x) ] (sigma_(1) J(-x)) = [ -rm(i) specvar sigma_(3) + Q_(0)(x) ] hat(J)(x).
  $
  于是
  $
    hat(J)_(x) = -rm(i) hat(specvar) sigma_(3) hat(J) + Q_(0) hat(J), quad hat(specvar) = specvar, quad hat(J)(x) = sigma_(1) J(-x).
  $ <ch3-eq-eigenvector-symmetry-xt>
  故对任意特征值 $specvar_(k) in CC_(+)$, $J_(k)(x)$ 与 $hat(J)_(k)(x) = sigma_(1) J_(k)(-x)$ 对应同一特征值, 从而线性相关:
  $
    J_(k)(x) = omega_(k) sigma_(1) J_(k)(-x),
  $ <ch3-eq-omega-relation>
  其中 $omega_(k) != 0$ 为常数. 由渐近式 @ch3-eq-eigenfunction-asymptotic, 在 $x -> -infinity$ 与 $x -> +infinity$ 两端分别比较得 $a_(k) = -omega_(k) b_(k)$ 与 $-b_(k) = omega_(k) a_(k)$, 从而 $omega_(k)^(2) = 1$, 即 $omega_(k) = plus.minus 1$. 归一化取 $a_(k) = 1$ 并重记 $-omega_(k)$ 为 $omega_(k) = plus.minus 1$, 得 $v_(k 0) = (1, omega_(k))^(T)$. 对伴随问题 @ch3-eq-eigenvalue-adjoint 取 $hat(K)(x) = K(-x) sigma_(1)$ 同理可得 $overline(v)_(k 0) = (1, overline(omega)_(k))$ ($overline(omega)_(k) = plus.minus 1$).
]

对于 $2 times 2$ Lax 对导出的逆空间和逆时空 NLS 方程, 散射数据的对称关系可通过初等变换得到, 这是二阶矩阵的优势. 然而对更高阶的 Lax 对 (如 $3 times 3$ Lax 对导出的四分量非局部 NLS 方程), 只能通过转置或 Hermitian 转置求解, 将在下一章讨论.

#remark[
  也可以直接对解 @ch3-eq-NLS-coupled-soliton 施加约化条件 @ch3-eq-reduction-reverse-x - @ch3-eq-reduction-reverse-xt 来提取散射数据 ${specvar_(k), overline(specvar)_(k), v_(k 0), overline(v)_(k 0), 1 <= k <= N}$ 的对称关系, 但上述基于谱问题的推导更简捷, 在逆散射与 RH 框架下也更具启发性.
]

=== 特征函数对称性与 RH 方法等价性

至此, 我们还有一个问题,

#problem[
  为何特征值问题所给出的离散特征值及特征向量的对称关系可以直接用于 RH 方法构造的 $N$ 孤子解? 具体而言, RH 核条件 $P^(+)(specvar_(k)) v_(k) = 0$ 与特征值问题 $J_(x) = U J$ 所确定的离散谱数据为何一致?
] <ch3-prob-RH-eigenvalue-consistency>

这一问题可参考 Ablowitz 1974 年论文 @ablowitz1974a 第二小节, 这里结合本文的符号体系给出简要证明.

#proof[
  不失一般性, 考虑驻定情形, $phi_(pm) = J_(pm) rm(e)^(-rm(i) specvar x sigma_(3))$, 则上半平面的 RH 矩阵为
  $
    P^(+)(specvar) = (phi_(-, 1), phi_(+, 2)) rm(e)^(rm(i) specvar x sigma_(3)).
  $
  设 $specvar_(k) in CC_(+)$ 是 $det P^(+)$ 的简单零点, 且
  $
    P^(+)(specvar_(k)) v_(k) = 0, quad v_(k) = rm(e)^(-rm(i) specvar_(k) x sigma_(3)) v_(k 0), quad v_(k 0) = (a_(k), b_(k))^(T).
  $
  则
  $
    P^(+)(specvar_(k)) v_(k) = (phi_(-, 1), phi_(+, 2)) v_(k 0) = a_(k) phi_(-, 1) + b_(k) phi_(+, 2) = 0.
  $ <ch3-eq-kernel-linear-combination>
  其中
  $
    phi_(-, 1) ~ mat(rm(e)^(-rm(i) specvar_(k) x); 0), quad x -> -infinity, quad phi_(+, 2) ~ mat(0; rm(e)^(rm(i) specvar_(k) x)), quad x -> +infinity.
  $
  另一方面, 设 $J_(k)$ 是特征值 $specvar_(k)$ 对应的离散特征函数, 其渐近系数向量为 $v'_(k 0) = (a'_(k), b'_(k))^(T)$. 由离散谱条件有
  $
    J_(k) -> mat(a'_(k) rm(e)^(-rm(i) specvar_(k) x); 0), quad x -> -infinity, quad J_(k) -> mat(0; -b'_(k) rm(e)^(rm(i) specvar_(k) x)), quad x -> +infinity.
  $
  由 Jost 解的唯一性,
  $
    J_(k) = a'_(k) phi_(-, 1) = -b'_(k) phi_(+, 2), quad forall x in RR.
  $
  从而
  $
    a'_(k) phi_(-, 1) + b'_(k) phi_(+, 2) = 0.
  $ <ch3-eq-kernel-linear-combination-2>
  比较 @ch3-eq-kernel-linear-combination 与 @ch3-eq-kernel-linear-combination-2: 因 $specvar_(k)$ 是 $det P^(+)$ 的简单零点, $ker P^(+)(specvar_(k))$ 为一维空间, 故存在 $c_(k) != 0$ 使
  $
    v_(k 0) = c_(k) v'_(k 0).
  $
  选取相同的标量规范可令 $c_(k) = 1$, 因而 $v_(k 0) = v'_(k 0)$. 下半平面的伴随问题同理: 由 $J_(pm)^(-1)$ 的行向量构成在 $CC_(-)$ 解析的 $P^(-)(specvar)$, 对左核条件 $overline(v)_(k) P^(-)(overline(specvar)_(k)) = 0$ 结合渐近式 @ch3-eq-eigenfunction-adjoint-asymptotic, 即得 $overline(v)_(k 0) = overline(v)'_(k 0)$.
]

现在我们可以对 @ch3-prob-RH-eigenvalue-consistency 做肯定的回答: 不但可以对原问题求对称性, 也可联立原问题和伴随问题求解对称性.

或许读者意识到, 因为 $2 times 2$ 情形存在 Pauli 矩阵可随意切换行列, 使得原问题和伴随问题的特征值问题可以相互转化. 然而, 对于更高阶的 Lax 对, 例如 $3 times 3$ Lax 对, 其散射数据的对称关系无法通过初等变换得到, 只能通过转置或 Hermitian 转置得到, 是否仍有类似的结果?

为此我们在下一章节将视角转向 $3 times 3$ AKNS 系统导出的逆空间 NLS 方程, 分别采用两种方法求解, 仍可得到与本章三个定理类似的结果.

// == 动力学分析

// 在本节中, 我们将利用前一节中得到的散射数据的对称关系, 分析逆空间, 逆时间和逆时空 NLS 方程的孤子动力学行为. 我们仅考虑 $N = 1$ 和 $N = 2$ 的情形, 重点在于双孤子是否为单孤子的简单 (非线性) 叠加, 或是表现出更复杂的相互作用行为. 为此我们需要先考虑局部 NLS 方程孤子解的动力系统.

// 当 $N = 1$ 时, 局部 NLS 方程 @ch3-eq-NLS-local 的孤子解为
// $
//   q(x, t) = 2 eta_1 sech(2 eta_1 (x + 4 xi_1 t) + c_1) rm(e)^(-2 rm(i) xi_1 x - 4 rm(i) (xi_1^2 - eta_1^2) t),
// $ <ch3-eq-local-one-soliton>
// 其中 $specvar_1 = xi_1 + rm(i) eta_1$, $eta_1 > 0$, $c_1$ 为实常数.

// #remark[
//   原稿把局部 NLS 单孤子写成 $q = -4 rm(i) a_1 b_1^* Im(specvar_1) slash (abs(a_1)^2 rm(e)^(2 rm(i) specvar_1^* x + 4 rm(i) (specvar_1^*)^2 t) + abs(b_1)^2 rm(e)^(2 rm(i) specvar_1 x + 4 rm(i) specvar_1^2 t))$. 该式的指数位置与 @ch3-eq-soliton-determinants 的 $Lambda = sigma_3$ 结构不一致, 且分母不是 $cosh$ 型; 直接代入 @ch3-eq-NLS-local 可验证其不满足方程. 正确的基准是 @ch3-eq-local-one-soliton, 它由 @ch3-eq-NLS-coupled-soliton 在 $N = 1$、$overline(specvar)_1 = specvar_1^*$、$overline(v)_(1 0) = v_(1 0)^(dagger)$ 下化简得到. 下文的非局部单孤子公式均以 @ch3-eq-local-one-soliton 为基准核对.
// ]

// 且二 ($N$) 孤子一般不是单孤子的线性叠加, 而是非线性叠加; 其相互作用由所有 $specvar_k$ 与 $v_(k 0)$ 共同决定.

// === 逆空间 NLS 方程的动力学分析

// 对于逆空间取 $N = 1$ 时, 由 @ch3-thm-NLS-inverse-x 知 $specvar_1 = -specvar_1^*$, 故 $Re(specvar_1) = 0$. 令 $specvar_1 = rm(i) eta_1 in rm(i) RR_+$, $overline(specvar)_1 = rm(i) overline(eta)_1 in rm(i) RR_-$, 对应的特征向量为 $v_(1 0) = (1, rm(e)^(rm(i) theta_1))^T$, $overline(v)_(1 0) = (1, rm(e)^(rm(i) overline(theta)_1))$.

// 将上述数据代入 @ch3-eq-NLS-coupled-soliton, 得到的是静止的局域解: 由于 $specvar_1, overline(specvar)_1$ 均为纯虚数, @ch3-eq-soliton-phase 中的 $theta_1, overline(theta)_1$ 的实部分别为 $eta_1 x$ 与 $-overline(eta)_1 x$, 故 $rm(e)^(theta_1 + overline(theta)_1)$ 的实部为 $(eta_1 - overline(eta)_1) x$. 当 $eta_1 > 0 > overline(eta)_1$ 时, 该因子在 $x -> plus.minus infinity$ 时分别由一项主导, 分母在两端增长, 解在两端衰减, 且不含 $x - V t$ 型的平移, 故孤子不移动.

// #remark[
//   原稿的 $N = 1$ 公式写成 $q = 2 (eta_1 - overline(eta)_1) slash (rm(e)^(Delta_1) + rm(e)^(overline(Delta)_1))$, 其中 $Delta_1 = -(2 rm(i) eta_1 x + 4 rm(i) eta_1^2 t - rm(i) theta_1)$, $overline(Delta)_1 = -(2 overline(eta)_1 x + 4 rm(i) overline(eta)_1^2 t + rm(i) overline(theta)_1)$. 该式有两处问题: (i) 第一项 $2 rm(i) eta_1 x$ 是纯虚数, 而 $Delta_1$ 的其余部分也是纯虚数, 于是 $rm(e)^(Delta_1)$ 是模 $1$ 的相位, 分母 $rm(e)^(Delta_1) + rm(e)^(overline(Delta)_1)$ 振荡并会出现零点, 不能给出局域解; 正确的指数组合应含 $theta_1 + overline(theta)_1$ (实部 $(eta_1 - overline(eta)_1)x$) 与 $theta_1 - overline(theta)_1$; (ii) 第二项中的 $2 overline(eta)_1 x$ 也应与第一项保持同一类型 (即为 $2 rm(i) overline(eta)_1 x$ 或统一为实指数), 不能一项实一项虚. 因此原稿的 $Delta_1, overline(Delta)_1$ 不能作为逆空间单孤子的闭式; 正确的闭式应直接由 @ch3-eq-NLS-coupled-soliton 在纯虚特征值下化简, 其中相位常数 $theta_1, overline(theta)_1$ 由约化 $r = -q^*(-x)$ 固定, 不能任意取. 该闭式的显式化简列入本章“未决问题”.
// ]

// 尽管如此, 可以确定的是: 逆空间的 $N = 1$ 解是静止的局域孤子, 其中心位置和幅度由 $eta_1, overline(eta)_1$ 以及相位常数决定; 当 $eta_1 = -overline(eta)_1$ 时, 两指数因子的实部相同, 解退化为常数背景上的局域波包, 需单独讨论. 对 $N = 2$, 两个纯虚特征值对应的孤子一般不是单孤子的线性叠加: 由于 @ch3-eq-soliton-determinants 的分母是含 $rm(e)^(plus.minus(theta_j + overline(theta)_k))$ 的行列式, 交叉项 $j != k$ 会改变两个孤子的中心与相位, 其具体相互作用还依赖于 $theta_1, theta_2$ 的相对符号. 仅凭 $Im(specvar_1) != Im(specvar_2)$ 不能断言“完全不同”; 需要的是两个孤子的实指数增长率 $eta_1 - overline(eta)_1$ 与 $eta_2 - overline(eta)_2$ 同号或异号, 以及相位常数是否满足共振条件. 这些条件列入“未决问题”.

// === 逆时间 NLS 方程的动力学分析

// 对于逆时间情形, 取 $N = 1$, 由 @ch3-thm-NLS-inverse-t 知 $overline(specvar)_1 = -specvar_1$, 且 $overline(a)_1 = a_1, overline(b)_1 = b_1$. 将 $a_1 = 1, b_1 = b$ 代入 @ch3-eq-NLS-coupled-soliton, 得
// $
//   q(x, t) = -4 rm(i) specvar_1 b (rm(e)^(-4 rm(i) specvar_1^2 t))/(rm(e)^(-2 rm(i) specvar_1 x) + b^2 rm(e)^(2 rm(i) specvar_1 x)).
// $ <ch3-eq-soliton-reverse-t>

// 记 $specvar_1 = xi + rm(i) eta$, $eta > 0$, $b = abs(b) rm(e)^(rm(i) phi)$. 分母
// $
//   D(x) = rm(e)^(-2 rm(i) specvar_1 x) + b^2 rm(e)^(2 rm(i) specvar_1 x) = rm(e)^(-2 rm(i) xi x) (rm(e)^(2 eta x) + abs(b)^2 rm(e)^(2 rm(i) phi) rm(e)^(-2 eta x))
// $
// 与 $t$ 无关, 故解的“形状”(极点与极值的位置) 不随时间移动, 即孤子是静止的. 但分子的模为 $4 abs(specvar_1) abs(b) rm(e)^(8 xi eta t)$, 因此:
// + 当 $xi = 0$ (即 $specvar_1$ 为纯虚数) 时, 幅度不随时间变化, 解是真正的静止孤子;
// + 当 $xi != 0$ 时, 幅度按 $rm(e)^(8 xi eta t)$ 增长或衰减, 解不是稳定的孤立波.

// 分母的零点满足 $rm(e)^(4 eta x) = -abs(b)^2 rm(e)^(2 rm(i) phi)$. 由于左边为正实数, 必须有 $rm(e)^(2 rm(i) phi) = -1$, 即 $b$ 为纯虚数; 此时零点位于 $x_0 = ln abs(b) slash (2 eta)$. 因此:
// + 若 $b$ 不是纯虚数, 分母无实零点, 解在 $RR$ 上光滑且局域;
// + 若 $b$ 为纯虚数, 解在 $x = x_0$ 处坍缩 (blow-up), 且该坍缩位置不随时间移动.

// #remark[
//   原稿断言“不论 $specvar_1$ 取何值, 孤子解始终是静止的, 且不会坍缩”. 前半句 (形状静止) 正确, 但后半句不成立: $b$ 为纯虚数时 $N = 1$ 解已经坍缩; 此外 $xi != 0$ 时幅度指数增长或衰减, 也不是通常意义下的稳定孤子. 原稿的“静止”应理解为“形状不移动”, 不能理解为“幅度不变”.
// ]

// 对 $N = 2$, 解的分母是 $2 times 2$ 行列式, 其零点由 $specvar_1, specvar_2, b_1, b_2$ 共同决定. 仅条件 $Im(specvar_1) != Im(specvar_2)$ 既不是坍缩的充分条件, 也不是必要条件: 坍缩要求分母中两项的模相等且相位相反, 这还依赖于 $b_1, b_2$ 的相位以及 $Re(specvar_j^2)$ 的符号. 一个可证的点是: 当 $Im(specvar_1) != Im(specvar_2)$ 时, 两个孤子的实指数增长率不同, 因而它们一般不能保持固定的相对位置, 双孤子解不是单孤子的简单叠加; 但是否“反复坍缩”需要额外的相位共振条件. 精确的坍缩判据列入“未决问题”.

// === 逆时空 NLS 方程的动力学分析

// 对于逆时空情形, 取 $N = 1$, 由 @ch3-thm-NLS-inverse-xt 知 $v_(1 0) = (1, omega_1)^T$, $overline(v)_(1 0) = (1, overline(omega)_1)$, 其中 $omega_1, overline(omega)_1 = plus.minus 1$. 代入 @ch3-eq-NLS-coupled-soliton 得
// $
//   q(x, t) = 2 rm(i) (overline(specvar)_1 - specvar_1) (overline(omega)_1 rm(e)^(-2 rm(i) overline(specvar)_1 x - 4 rm(i) overline(specvar)_1^2 t))/(1 + omega_1 overline(omega)_1 rm(e)^(-2 rm(i) (overline(specvar)_1 - specvar_1) x - 4 rm(i) (overline(specvar)_1^2 - specvar_1^2) t)).
// $ <ch3-eq-soliton-reverse-xt>

// 记 $Delta = -2 rm(i) (overline(specvar)_1 - specvar_1) x - 4 rm(i) (overline(specvar)_1^2 - specvar_1^2) t = A (x - V t)$, 其中 $A = -2 rm(i) (overline(specvar)_1 - specvar_1)$, $V = -2 Im(overline(specvar)_1^2 - specvar_1^2) slash Im(overline(specvar)_1 - specvar_1)$. 这里 $V$ 是 $Re(Delta)$ 的等值线 (即等模线) 的速度, 也是相位 $Im(Delta)$ 的等值线的速度.

// 在直线 $x = V t$ 上, $Delta = rm(i) gamma t$, 其中
// $
//   gamma = -2 V Re(overline(specvar)_1 - specvar_1) - 4 Re(overline(specvar)_1^2 - specvar_1^2) = -4 abs(specvar_1 - overline(specvar)_1)^2 (Im(specvar_1 + overline(specvar)_1))/(Im(specvar_1 - overline(specvar)_1)).
// $ <ch3-eq-soliton-phase-gamma>
// 在该直线上
// $
//   abs(q(V t, t)) = 2 abs(overline(specvar)_1 - specvar_1) (rm(e)^(beta t))/(abs(1 + omega_1 overline(omega)_1 rm(e)^(rm(i) gamma t))),
// $ <ch3-eq-modulus-on-line>
// 其中
// $
//   beta = 2 V Im(overline(specvar)_1) + 4 Im(overline(specvar)_1^2) = -8 (Im(specvar_1) Im(overline(specvar)_1) Re(overline(specvar)_1 - specvar_1))/(Im(overline(specvar)_1 - specvar_1)).
// $ <ch3-eq-soliton-phase-beta>

// #remark[
//   原稿写“在直线 $x = V t$ 上模取得最大值”. 这一说法需要修正: $x = V t$ 是 $Delta$ 取纯虚值的直线, 即两指数项 $1$ 与 $omega_1 overline(omega)_1 rm(e)^(Delta)$ 的模相等的直线; 它一般不是 $abs(q)$ 的峰值轨迹. 对 $abs(q)$ 关于 $x$ 求极值, 由
//   $
//     partial_x ln abs(q)^2 = 2 Im(overline(specvar)_1) - 2 Re(omega_1 overline(omega)_1 A rm(e)^(Delta) slash (1 + omega_1 overline(omega)_1 rm(e)^(Delta))) = 0
//   $
//   给出的峰值位置一般偏离 $x = V t$, 且当 $gamma != 0$ 时峰值随时间振荡. 数值回验 (取 $specvar_1 = 0.3 + 0.8 rm(i)$, $overline(specvar)_1 = 0.5 - 0.6 rm(i)$, $omega_1 = overline(omega)_1 = 1$) 显示峰值与 $V t$ 的偏移约为 $0.11$, 且偏移随 $t$ 缓慢变化. 因此 $V$ 应解释为等模线速度, 而不是峰值速度.
// ]

// 由 @ch3-eq-modulus-on-line, 动力学行为由 $beta$ 与 $gamma$ 的符号决定:
// + 若 $Im(specvar_1 + overline(specvar)_1) != 0$, 则 $gamma != 0$. 此时:
//   - 当 $omega_1 overline(omega)_1 = 1$ 时, 分母为 $abs(1 + rm(e)^(rm(i) gamma t)) = 2 abs(cos(gamma t slash 2))$, 解在 $gamma t = (2 k + 1) pi$ 处坍缩, 坍缩周期为 $T = 2 pi slash abs(gamma)$;
//   - 当 $omega_1 overline(omega)_1 = -1$ 时, 分母为 $abs(1 - rm(e)^(rm(i) gamma t)) = 2 abs(sin(gamma t slash 2))$, 解在 $gamma t = 2 k pi$ 处坍缩, 周期仍为 $T = 2 pi slash abs(gamma)$, 但坍缩时刻整体平移半个周期.
// + 若 $Im(specvar_1 + overline(specvar)_1) = 0$, 则 $gamma = 0$. 此时只有 $omega_1 overline(omega)_1 = 1$ 才能给出非零分母; 若 $omega_1 overline(omega)_1 = -1$, 分母恒为零, 公式退化, 该参数组合不给出孤子解. 在 $omega_1 overline(omega)_1 = 1$ 且 $gamma = 0$ 时, $abs(q)$ 沿 $x = V t$ 为 $2 abs(overline(specvar)_1 - specvar_1) rm(e)^(beta t)$.
// + 若 $Re(overline(specvar)_1 - specvar_1) != 0$, 则 $beta != 0$, 孤子的幅度按 $rm(e)^(beta t)$ 增长或衰减; 若 $Re(overline(specvar)_1 - specvar_1) = 0$, 则 $beta = 0$, 幅度不随时间变化. 注意 $beta != 0$ 与 $gamma != 0$ 可以同时成立, 此时解在整体增长/衰减的同时反复坍缩.

// 因此, 逆时空单孤子的完整参数条件为: 正则 (不坍缩) 且幅度有界的解要求 $Im(specvar_1 + overline(specvar)_1) = 0$, $Re(overline(specvar)_1 - specvar_1) = 0$, 且 $omega_1 overline(omega)_1 = 1$; 此时 $specvar_1$ 与 $overline(specvar)_1$ 关于实轴对称, 解是匀速移动的稳定孤子.

// 最后, 关于多孤子: 由于逆时空情形的 $C_+$ 与 $C_-$ 特征值完全独立, 且每个 $v_(k 0)$ 只有两种选择 ($omega_k = plus.minus 1$), 与局部 NLS 相比确实有更多可能的组合. 但这不意味着“几乎不会发生复杂耦合”. 事实上, 每个孤子的中心、速度和相位都由 $(specvar_k, overline(specvar)_k, omega_k)$ 决定, 当两个孤子的速度 $V_k$ 不同或相近时, 会发生追及或分离; 当 $V_1 = V_2$ 时, 两个孤子保持相对距离, 其叠加由行列式中的交叉项决定, 一般不是简单的线性叠加. 因此本节只保留如下有依据的陈述: $N = 2$ 解一般不是两个 $N = 1$ 解的线性叠加; 其具体相互作用 (追及、分离、共振) 由 $V_1, V_2$ 与相位常数决定, 需要逐参数讨论. 原稿“几乎不会发生复杂耦合”的说法没有证明, 已删除.

// #remark[
//   本章的动力学结论均以 $N = 1$ 的显式公式 @ch3-eq-soliton-reverse-t, @ch3-eq-soliton-reverse-xt 为准; 这两个公式已用符号计算直接代入对应的非局部方程回验 (残差为零). 逆空间的 $N = 1$ 闭式因原稿指数错误未能直接回验, 仅保留定性结论并列入“未决问题”.
// ]

// === 谱数据与波形：三种非局部情形的对照

// #figure(
//   ch3-reduction-pairing(),
//   caption: [四种约化的特征值配对：局部 NLS 为 $(specvar, specvar^*)$; 逆空间为 $(specvar, -specvar^*)$ 且同半平面; 逆时间为 $(specvar, -specvar)$ 且相对半平面; 逆时空的两个半平面谱点独立.],
// ) <ch3-fig-reduction-pairing>

// 三种非局部方程的波形差异可以压缩成一张表. 表中的“波形”均指 $N = 1$ 的无反射解; 更一般的参数条件见前述各小节, 一般词典见附录 A.

// #figure(
//   table(
//     columns: (auto, auto, auto, auto, auto),
//     align: (left, center, center, left, left),
//     stroke: 0.5pt,
//     inset: 5pt,
//     [方程], [谱点配对/区域], [特征向量], [$N=1$ 波形], [有界/正则与运动],
//     [局部 NLS],
//     [$(specvar, specvar^*)$ 相对半平面],
//     [$overline(v)=v^dagger$],
//     [sech 亮孤子],
//     [$eta > 0$ 有界; 速度 $-4 xi$],

//     [逆空间],
//     [$(specvar, -specvar^*)$ 同半平面; $N=1$ 纯虚],
//     [$hat(v)=sigma_1 v^*$],
//     [静止局域波],
//     [$eta > 0$ 且分母无零点; 静止],

//     [逆时间],
//     [$(specvar, -specvar)$ 相对半平面],
//     [$overline(v)=v^T$],
//     [形状静止],
//     [$b$ 非纯虚时分母无零点; $xi != 0$ 时幅度指数变化],

//     [逆时空],
//     [两半平面独立],
//     [$v=(1,omega)^T, omega=plus.minus 1$],
//     [移动孤子],
//     [$Im(specvar+overline(specvar))=0$, $Re(overline(specvar)-specvar)=0$ 且 $omega overline(omega)=1$ 时有界; 速度 $V$ 由公式给出],
//   ),
//   caption: [三种非局部 NLS 方程的谱数据—波形对照. 表中只列 $N=1$ 的典型行为; 逆空间的一般闭式与逆时间/逆时空的 $N=2$ 坍缩判据仍是待证问题.],
//   kind: table,
//   supplement: [表],
// ) <ch3-tab-nonlocal-waveform>

// 读表时先看第二列: 谱点配对决定了波形是否可能移动、是否必须静止; 再看第三列: 特征向量约束决定了极化与相位; 最后看第五列: 有界/正则条件必须与谱点区域同时满足. 这张表只汇总已证结论, 不把“逆空间一定静止”“逆时间一定不坍缩”之类原稿断言当作普遍规律.

// 关于“谱点实部控制速度、虚部控制振幅与宽度”的一般陈述, 以及束缚态与简单零点的对应, 见 @app-thm-bound-states 与 @app-thm-motion; 本节的非局部情形只需把谱数据替换为表中的对称数据.
