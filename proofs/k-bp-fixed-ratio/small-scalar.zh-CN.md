# 正超模曲率时的显式标量方程

[完整结论](fixed-ratio.zh-CN.md) · [English](small-scalar.md) · [近等容量时的精确比](near-equality.zh-CN.md) · [等容量处的右导数](derivative.zh-CN.md) · [曲率 $`(\alpha,\beta)=(0.9,0.2)`$ 下的认证比例区间](small-certificate.zh-CN.md)

设 $`0\lt \beta\lt \alpha\lt 1`$ 且 $`r\gt qM`$。沿用 $`q=1-\alpha`$、$`r=1-\beta`$、等容量系数 $`M`$ 及其最优角 $`\theta_*`$。记 $`\rho=1+\delta\gt 1`$。对所有充分小的 $`\delta\gt 0`$，以下公式给出精确系数 $`R_\delta=r/\gamma_{1+\delta}`$。对具体的正数 $`\delta`$，只要满足所列实现条件，也可由此认证精确系数。

对试探系数 $R$，定义

$$
Q_R=\alpha R-\beta,\qquad
v_R=\left(1-\frac{\alpha(1+\alpha)(r-qR)}{Q_R}\right)^{1/(1+\alpha)},\qquad
\kappa_R=\left(\frac{\alpha(R+\beta-1-\alpha)}{Q_R}\right)^{1/(1+\alpha)} .
$$

在 $M$ 附近，这些量均为正，且 $v_R<1$。标量方程为

**(S14)**

$$
\boxed{\displaystyle
\delta=\frac{2\kappa_R-\alpha R/Q_R}{1-v_R}.}
$$

在 $`M`$ 附近，其根唯一。要认证某个给定 $`\delta\gt 0`$ 所对应的根，要求 $`R\ge2`$、$`Q_R\gt 0`$、$`0\lt v_R\lt 1`$、$`\kappa_R\gt 0`$。定义

$$
u=(\kappa_R/v_R)^\alpha,\qquad
x_c=2(1-u^{1/\alpha}),\qquad
t=1-\frac{\beta}{Q_R},\qquad
p=\kappa_R^\alpha .
$$

实现条件为

**(S15)**

```math
0\lt u\lt 1,\qquad 0\lt x_c\lt t\lt 1,\qquad
p\gt qu,\qquad
(1-t)p+\frac{\delta(u-p)}{\alpha}\ge\delta u .
```

这里，$`x_c`$ 是新增比较动作首次与主要比较动作价格相等的时刻。在时刻 $`t`$，主要比较动作的价格停在 $`p`$。最后一个不等式保证有足够的早期覆盖预算将新增动作的价格压至曲率下限。

## 由前 $a$ 步得到的全局界

令 $Y_\delta(C,F,U)$ 为从零出发、导数为下式的流在终点的高度

**(S16)**

```math
\max\left\{
\frac{C-y-\alpha F}{2-x},\ \frac{C-(1+\alpha)y}{2-x},\ \frac{C+U-(1+\alpha)y}{2+\delta-x}
\right\}.
```

记 $Y_\delta(F,U)=Y_\delta(2,F,U)$，与 (S1) 相同。式 (E2) 的提取只使用前 $a$ 步，其中 $a$ 为较小容量。把 $h(S)$ 归一化为一后，对两个容量都增长、比例趋于 $1+\delta$ 的序列，它给出 $H\ge Y_\delta(C,F,W)-o(1)$。具体地，(E2) 对 $D$ 的候选约束含有 $W+G$，把它替换为 $W$ 仍得有效下界。三个离散不等式对应 (S16) 的单调显式更新。在此归一化下有 $qW+G\le T\le1$。略去 (E2) 第一式中的 $L_t$，用通常的 $2a$ 项比较流得到 $F\le C\le 2^{1+\alpha}$。故流的参数有界。显式迭代误差为 $O(1/a)$，趋零的容量比例误差引起的变化为 $o(1)$。

对任意 $R\ge2$，现在有

**(S17)**

$$
r h(O)-R h(S)\le
C-\beta F+rW-R\bigl(Y_\delta(C,F,W)+qW\bigr)+(1-R)G+o(1).
$$

这是 (E2) 的比较分子界及 $T\ge qW+G$ 的直接结果，允许前 $a$ 步中任意标签选择和任意共同动作。若对所有 $F,U\ge0$ 都有 $2-\beta F+rU-R(Y_\delta(F,U)+qU)\le0$，则 $(C,F,U)$ 的正齐次性给出对每个 $C>0$ 的同一界。由连续性，它对 $C=0$ 也成立。此时 (S17) 给出极限系数的上界 $R$。

固定 $`\delta`$ 后，$`Y_\delta(F,U)`$ 是 $`(F,U)`$ 的凸函数。(S16) 中每个向量场关于 $`(y,F,U)`$ 都是仿射的，因此两个解的加权平均是相应参数对加权平均后的上解。标量比较即证此断言。故试探净收益

**(S18)**

$$
2-\beta F+rU-R\bigl(Y_\delta(F,U)+qU\bigr)
$$

是凹函数。梯度与函数值都为零的内点可微点即给出全局上界，对其他参数组合所形成的各个流阶段均有效。

## 求解驻点方程

对 $`0\lt u\lt 1`$，取 $`U=\delta u`$ 并令 $`x_c=2(1-u^{1/\alpha})`$。设 (S16) 的第一项在 $`t\in(x_c,1)`$ 开始取到最大值。令 $`s=1+\delta`$、$`D=2+\delta-t`$、$`L=\delta+2u^{1/\alpha}`$，记 $`p=u(D/L)^\alpha`$，并令 $`A`$ 为 $`t`$ 处的高度。第二项给出至 $`x_c`$ 为止的价格 $`w(x)=(1-x/2)^\alpha`$。第三项给出 $`x_c`$ 到 $`t`$ 的价格 $`u[(2+\delta-x)/L]^\alpha`$。第一项此后将价格固定在 $`p`$。使第一项与第三项在 $`t`$ 处相等，得到

**(S19)**

$$
A=\frac{2+\delta u-Dp}{1+\alpha},\qquad
F=A-\frac{\delta(u-p)}{\alpha},\qquad
Y=A+(D-s)p .
$$

反过来，对任意 $`0\lt x_c\lt t\lt 1`$，(S19) 都给出上述三阶段的解。在 $`t`$ 之前，$`\alpha y-\delta(u-y')_+`$ 严格增至 $`\alpha F`$，因此第一项不超过当前取到最大值的一项。$`t`$ 之后，该量在恒价路径上至少为 $`\alpha F`$。在价格递减段，$`x_c`$ 前由第二项取到最大值，之后由第三项取到。特别地，$`\partial_t F=(2-t)p/D\gt 0`$。对固定的 $`\delta\gt 0`$，$`(t,u)\mapsto(F,U)`$ 是局部光滑坐标变换，终点高度在该点可微。

令

$$
Z_R=r+\beta/\alpha-qR-\frac{R+\beta}{1+\alpha},
\qquad V_R(D)=-\frac{Q_R D}{1+\alpha}+Rs-\frac{\beta\delta}{\alpha}.
$$

将 (S19) 代入 (S18)，得到 $2-2(R+\beta)/(1+\alpha)+\delta u Z_R+V_R(D)p$。关于 $D$ 的导数为零，当且仅当

$$
D=s+\frac{\beta}{Q_R},\qquad V_R(D)=\frac{Q_R D}{\alpha(1+\alpha)}.
$$

固定 $D$，有 $\partial_u p=\delta p/(uL)$，故关于 $u$ 的净收益导数为零，当且仅当 $Z_R+V_R(D)p/(uL)=0$。等价地，

$$
(D/L)^{1+\alpha}=-\frac{\alpha(1+\alpha)Z_R}{Q_R}=v_R^{1+\alpha}.
$$

在此点，净收益为 $2-2(R+\beta)/(1+\alpha)-2Z_R u^{1+1/\alpha}$。将其置零得到 $u^{1/\alpha}=\kappa_R/v_R$。代回 $D/L=v_R$ 即得 (S14)。反向代入同一组恒等式可知，满足所述条件的根使净收益及两项偏导数均为零。

(S2) 中的两组比较动作构造可实现这一驻点。每个新增动作的单点值为 $u$，其中 $\alpha$ 比例是共享覆盖。(S15) 的最后一个不等式恰为 $F+\delta u\le Y$。若取等号，可将 $t$ 略微提前，为取整留出严格余量，因为 $\partial_t F>0$ 且 $Y_\delta(F,U)$ 关于 $F$ 不增。每个主要比较动作的覆盖损失小于其指定单位价格的 $\alpha$ 倍，所以互补权保持非负。首个同元素比较动作的互补权为一，它和另一正权相容动作一起见证实际曲率 $\beta$。任一新增动作见证实际曲率 $\alpha$。构造的末段收益在极限恰为 $q\delta u$。结合 (S17) 与凹性，即得 $\gamma_{1+\delta}=r/R$。

## 局部唯一性与数值代入

在 $`R=M`$ 处，令 $`D_*=2-\theta_*`$，并回顾 $`\beta=M\alpha(1-\theta_*)/D_*`$ 及 $`M J(\theta_*)=2-\beta I(\theta_*)`$。由此得到 $`Q_M=\alpha M/D_*`$ 及

```math
2(M+\beta-1-\alpha)=D_*w(\theta_*)Q_M/\alpha,\qquad
\kappa_M=D_*/2,\qquad v_M=z_* .
```

这里的 $z_*$ 是右导数公式 (E1) 中介于零和一之间的量。因此 (S14) 的右侧在 $M$ 处为零。其分子在该点的导数为正，因为

$$
\frac{d}{dR}\kappa_R^{1+\alpha}=
\frac{\alpha(1+\alpha)(\alpha-\beta)}{Q_R^2}>0,
\qquad
\frac{d}{dR}\frac{\alpha R}{Q_R}=-\frac{\alpha\beta}{Q_R^2}.
$$

解析反函数定理给出小 $`\delta`$ 时 $`M`$ 附近的唯一根。$`x_c,u`$ 的极限正是 (E7) 中的 $`x_*,u_*`$，而 $`t\to\theta_*\lt 1`$。在 $`\delta=0`$ 处，(S15) 最后一个不等式的左边为 $`(1-\theta_*)w(\theta_*)\gt 0`$，右边为零。还有 $`w(\theta_*)\gt q\ge qu_*`$。因此对充分小的正数 $`\delta`$，全部条件成立。

对 $(\alpha,\beta)=(0.9,0.2)$，下表是将数值代入 (S14) 和 (S19) 后的近似值。两行正 $\delta$ 在 85 位运算下的标量残差与试探净收益残差均小于 $3\times10^{-84}$。这些小数仅检验所列参数点，(S15) 成立的最大区间另需确定。

| $\delta$ | $R$ | $r/R$ | $Y-F-\delta u$ |
|---:|---:|---:|---:|
| $0$ | $2.4024922631243793$ | $0.3329875447588833$ | $0.059605555867$ |
| $0.05$ | $2.4269145886190435$ | $0.3296366521308910$ | $0.031224796952$ |
| $0.10$ | $2.4512243174154279$ | $0.3263675194131235$ | $0.002171066344$ |
