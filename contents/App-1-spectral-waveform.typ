#import "/styles/lib.typ": *

= 谱数据与孤子波形

本附录把第 2 章的局部 NLS 结果整理成一份可复用的“谱数据—波形”词典. 第 3、4 章的非局部与 $3 times 3$ 情形只在各自章节说明差异, 不重复这里的证明.

== 谱数据与波形参数

#definition[2×2 AKNS 谱数据][
  考虑第 2 章的聚焦 NLS 方程及其 Lax 对. 称有限集合
  $
    cal(D) = {(specvar_(k), v_(k 0)) : 1 <= k <= N}
  $
  为一组离散谱数据, 其中 $specvar_(k) in CC_(+)$ 是 $P_(+)$ 的简单零点, $v_(k 0) in CC^(2) without {0}$ 是对应的列零向量. 无反射情形下, 它还满足第 2 章的核条件与对称关系.
] <app-def-spectral-data>

#definition[单孤子参数字典][
  设 $specvar_(1) = xi + rm(i) eta$, $eta > 0$, 并把零向量规范为 $v_(1 0) = (c_(1), 1)^(T)$, 其中 $c_(1) != 0$. 写 $c_(1) = rm(e)^(sigma + rm(i) delta)$, $sigma, delta in RR$. 定义
  $
    A = 2 eta, quad W = 1 / (2 eta), quad V = -4 xi, quad x_(0)(t) = -4 xi t - sigma / (2 eta),
  $
  以及相位
  $
    Phi(x, t) = delta - 2 xi x - 4 (xi^(2) - eta^(2)) t.
  $
  分别称 $A, W, V, x_(0), Phi$ 为单孤子的振幅、宽度、速度、中心与相位.
] <app-def-soliton-parameters>

== 单孤子波形

#theorem[单孤子波形][
  在上述规范下, 无反射单孤子解为
  $
    q(x, t) = A rm(e)^(rm(i) Phi(x, t)) sech((x - x_(0)(t)) / W).
  $ <app-eq-one-soliton>
  等价地,
  $
    q(x, t) = 2 eta rm(e)^(rm(i) (delta - 2 xi x - 4 (xi^(2) - eta^(2)) t)) sech(2 eta (x + 4 xi t) + sigma).
  $ <app-eq-one-soliton-explicit>
] <app-thm-one-soliton>

#proof[
  由第 2 章的 $N = 1$ 公式
  $
    q = 2 rm(i) c_(1) rm(e)^(lambda_(1) - lambda_(1)^(ast)) / (M_(1 1)),
  $
  其中 $lambda_(1) = eta(x + 4 xi t) - rm(i) (xi x + 2 (xi^(2) - eta^(2)) t)$, 直接化简即得 @app-eq-one-soliton-explicit. 详见 @ch2-rem-n1-check.
]

== 有界性与正则性

#proposition[单孤子的有界性与正则性][
  设 $eta > 0$, $c_(1) != 0$. 则 @app-eq-one-soliton 给出 $q in C^(infinity)(RR^(2))$, 且
  $
    abs(q(x, t)) <= A, quad abs(q(x, t)) = A <==> x = x_(0)(t).
  $
  当 $abs(x - x_(0)(t)) -> infinity$ 时,
  $
    abs(q(x, t)) ~ 4 eta rm(e)^(-2 eta abs(x - x_(0)(t))) -> 0.
  $
] <app-prop-one-soliton-regular>

#proof[
  $sech$ 在 $RR$ 上光滑、取正值、在原点取最大值 $1$, 且按 $2 rm(e)^(-abs(s))$ 衰减. 代入 @app-eq-one-soliton 即得. 分母 $cosh((x - x_(0)) / W)$ 无零点, 故 $q$ 在全平面光滑.
]

#proposition[$N$ 孤子解的正则性][
  设 $N$ 个谱点 $specvar_(k) in CC_(+)$ 互异且为 $P_(+)$ 的简单零点, 无反射. 在 $det M != 0$ 的区域, @ch2-eq-NLS-soliton 给出光滑的 $q$. 若进一步假设 $det M$ 在 $RR^(2)$ 上处处非零, 且 $abs(det R slash det M)$ 在 $RR^(2)$ 上有界 (在无碰撞的孤子解中成立), 则 $q in C^(infinity)(RR^(2))$ 且有界; $det M = 0$ 的点对应孤子碰撞或解的正则性失效, 需单独处理.
] <app-prop-N-soliton-regular>

#proof[
  @ch2-eq-NLS-soliton 是 $det M$ 与 $det R$ 的比值; $M$ 与 $R$ 的元素由 $specvar_(k)$ 和 $c_(k)$ 的指数函数组成, 在 $det M != 0$ 处光滑. 有界性不能只由 $det M != 0$ 推出: 比值仍可能在无穷远处增长, 故需额外假设 $abs(det R slash det M)$ 有界; 在无碰撞的孤子解中, 该比值由 $sech$ 型因子控制, 因而是有界的.
]

== 波形单调性与参数增减性

#theorem[波形单调性][
  固定 $t$, 令 $s = (x - x_(0)(t)) / W$. 则
  $
    abs(q(x, t)) = A sech(s).
  $
  因此 $abs(q)$ 在 $(-infinity, x_(0)(t))$ 上严格递增, 在 $(x_(0)(t), infinity)$ 上严格递减; 峰值 $A$ 在 $x = x_(0)(t)$ 处取得, 且是唯一的全局最大值.
] <app-thm-monotonicity>

#proof[
  $rm(d) / (rm(d) s) sech(s) = -sech(s) tanh(s)$. 当 $s < 0$ 时 $tanh(s) < 0$, 故导数为正; 当 $s > 0$ 时导数为负; $s = 0$ 时导数为零. 再由 $sech(0) = 1$ 得最大值.
]

#proposition[参数增减性][
  固定 $xi$, 则振幅 $A = 2 eta$ 随 $eta$ 严格递增, 宽度 $W = 1 / (2 eta)$ 随 $eta$ 严格递减, 峰值处 $abs(q)$ 随 $eta$ 严格递增. 固定 $eta$, 速度 $V = -4 xi$ 随 $xi$ 线性递减; $xi = 0$ 时静止, $xi != 0$ 时匀速移动. 相位 $Phi$ 随 $delta$ 平移, 中心 $x_(0)$ 随 $sigma$ 平移.
] <app-prop-parameter-monotonicity>

#proof[
  由 @app-def-soliton-parameters 的定义直接求导: $(partial A) / (partial eta) = 2 > 0$, $(partial W) / (partial eta) = -1 / (2 eta^(2)) < 0$, $(partial V) / (partial xi) = -4 < 0$. 中心与相位对 $sigma, delta$ 的依赖由定义直接读出.
]

== 束缚态与离散谱

#theorem[束缚态与简单零点][
  在无反射、无谱奇异、零点简单的标准假设下, 下述对象一一对应:
  + $P_(+)$ 在 $CC_(+)$ 中的简单零点 $specvar_(k)$;
  + 空间 Lax 问题的 $L^(2)(RR)$ 束缚态;
  + 第 2 章 RH 核条件 $P_(+)(specvar_(k)) v_(k) = 0$ 的非零列向量 $v_(k)$;
  + $N = 1$ 时对应单孤子解 @app-eq-one-soliton 中的一个孤子; $N >= 2$ 时对应 $t -> plus.minus infinity$ 的一个渐近孤子分量.
  若 $specvar_(k) = xi_(k) + rm(i) eta_(k)$, 则对应束缚态按 $rm(e)^(-eta_(k) abs(x))$ 衰减, 孤子振幅为 $2 eta_(k)$, 速度为 $-4 xi_(k)$.
] <app-thm-bound-states>

#proof[
  由第 2 章的 Jost 解析性与简单零点讨论, $P_(+)(specvar_(k)) v_(k) = 0$ 等价于 $J_(-, 1)$ 与 $J_(+, 2)$ 在 $specvar_(k)$ 处的线性组合为零, 即存在满足左端衰减条件的非零解; 该解按 $rm(e)^(-eta_(k) abs(x))$ 衰减, 故属于 $L^(2)$. 反过来, $L^(2)$ 束缚态给出 $P_(+)$ 的零点. 振幅与速度的对应由 @app-thm-one-soliton 得到.
]

#remark[
  这里“束缚态数等于孤子数”只在无反射、零点简单的标准假设下成立. 若存在谱奇异、高阶零点或反散射数据不满足对称性, 束缚态与孤子的对应需要重新讨论; 第 3、4 章的非局部情形尤其如此.
]

== 运动、静止与相位

#theorem[运动与静止][
  单孤子的中心轨迹为 $x = x_(0)(t) = -4 xi t - sigma / (2 eta)$, 速度为 $V = -4 xi$. 因此:
  + $xi = 0$ 时孤子静止, 中心不随时间移动;
  + $xi != 0$ 时孤子匀速移动, 移动方向由 $xi$ 的符号决定;
  + 相位 $Phi$ 的时间频率为 $-4 (xi^(2) - eta^(2))$, 空间频率为 $-2 xi$; 当 $xi != 0$ 时, 相位速度与群速度 $V$ 一般不相等.
] <app-thm-motion>

#proof[
  由 @app-def-soliton-parameters 直接求导: $(rm(d) x_(0)) / (rm(d) t) = -4 xi = V$; $partial_(t) Phi = -4 (xi^(2) - eta^(2))$, $partial_(x) Phi = -2 xi$. 相位速度 $omega / k = 2 (xi^(2) - eta^(2)) / xi$ ($xi != 0$), 一般不等于 $-4 xi$.
]

== 非局部与高阶情形的适配

#remark[适用范围][
  本附录的定量结论以第 2 章的 $2 times 2$ 局部 NLS 为准. 对第 3 章的非局部方程, 只需把“谱数据”替换为该章定理给出的对称数据:
  + 逆空间: $(specvar_(k), hat(specvar)_(k)) = (specvar_(k), -specvar_(k)^(ast))$ 同半平面, $hat(v)_(k 0) = sigma_(1) v_(k 0)^(ast)$;
  + 逆时间: $(specvar_(k), overline(specvar)_(k)) = (specvar_(k), -specvar_(k))$ 相对半平面, $overline(v)_(k 0) = v_(k 0)^(T)$;
  + 逆时空: 两个半平面的谱点独立, $v_(k 0) = (1, omega_(k))^(T)$, $omega_(k) = plus.minus 1$.
  第 4 章的 $3 times 3$ 情形则把 $(specvar_(k), v_(k 0))$ 替换为 $(specvar_(k), overline(specvar)_(k), v_(k 0), overline(v)_(k 0))$, 并由 $rho = plus.minus 1$ 与极化向量 $arrow(a)$ 决定单孤子参数. 这些替换会改变“有界/坍缩/周期”的判据; 在 $3 times 3$ 情形, 振幅与速度由 $u, l$ 的实部、虚部之差共同决定, 不能直接套用 $2 times 2$ 的 $2 eta$ 公式, 但“谱点位置控制波形参数”的字典仍然成立.
] <app-rem-nonlocal-adaptation>