# 三标签等容量正尾区的一条显式极限公式

[English](three-label-branch.md) · **简体中文** · [定理与证书](README.zh-CN.md)

记 $`\gamma_3^=`$ 为三标签容量 $`(n,n,n)`$ 随 $`n\to\infty`$ 时的精确渐近贪心比。覆盖曲率 $`\alpha`$ 与互补曲率 $`\beta`$ 均取实际值，且 $`0\le\beta\lt \alpha\lt 1`$。令 $`q=1-\alpha`$、$`r=1-\beta`$、$`\mu=1-\beta/\alpha`$。

设 $`v=\alpha^{2/(1+\alpha)}`$，以 $`v(\alpha_0)=1/2`$ 和 $`4v(\alpha_1)=2+\alpha_1`$ 定义 $`\alpha_0,\alpha_1`$，其中 $`\alpha_1\gt \alpha_0`$。两者约为 $`0.578621`$ 和 $`0.717504`$。对每个 $`\alpha\in[\alpha_0,\alpha_1]`$ 及 $`0\le\beta\le\beta_c(\alpha)`$，精确值为

**(1)**

```math
\boxed{\displaystyle
\beta_c(\alpha)=\frac{\alpha(2v-1)}{2v-\alpha},
\qquad
\gamma_3^=\frac{1-\beta}
 {1+\alpha-\beta+\alpha^2/(2v-\alpha)} .}
```

在上述 $`\alpha`$ 区间内，已知正尾条件 $`r/q\gt R_2^0`$ 恰在 $`\alpha\gt \alpha_0`$ 且 $`\beta\lt \beta_c(\alpha)`$ 时成立。这里 $`R_2^0=r/\gamma_2^=`$ 是一个普通阶段的零尾逆系数。当 $`\beta=\beta_c`$ 时，可以用同系数的零尾轨迹替代下文的匹配轨迹。保证对每种平局规则成立。容量均为指定的整数 $`n`$、曲率精确而且贪心选择严格的有限实例趋于该值。 [有限实例构造与奇数标签正尾判据](https://github.com/puzi12138/k-bp-greedy-ratios/blob/cdf882df616f94eb1475fa1c04013dfad5fa475c/proofs/k-bp-fixed-n-directions/equal.md)

函数 $`v`$ 从零严格增至一。在 $`v\ge1/2`$ 时，其导数大于 $`v/\alpha`$，故 $`4v-2-\alpha`$ 在该区间严格递增，左端为负、右端为正。于是 $`\alpha_1`$ 存在且唯一。

## 价格切割

将第一阶段末价归一为一。它也是额外到期的比较列的价格。若末价为零，由共享总预算可知逆系数至多为 $`1+\mu\alpha`$。末价为正时，归一化保持逆系数。记 $`\nu_H,\nu_T`$ 为两个阶段各自的价格分布，质量均为一，支撑分别落在 $`[1,\infty)`$ 与 $`[0,1]`$。令 $`\nu=\nu_H+\nu_T`$、$`H=\int z\,d\nu(z)`$。共享之前的到期总价值是 $`H+1`$，其中额外的一来自末价为一的批量比较列。对 $`c,z\ge0`$，定义

**(2)**

```math
\ell_c(z)=(\min(c,z/q)-z)_+,\qquad
C(c)=\alpha\int_{z\gt c}z\,d\nu(z)+\int\ell_c(z)\,d\nu(z)+\ell_c(1).
```

可达的总共享量为 $`W=\inf_{c\ge0}C(c)`$，逆系数是 $`(H+1+\mu W)/H`$ 的上确界。

对有限表，一个行价 $`c`$ 首次出现之前的供给恰来自所有价格 $`\gt c`$ 的行。将未到期列在高度 $`c`$ 下剩余的可用区间计作 $`\ell_c`$。先前或当步到期的价格均不小于 $`c`$，对应的这项为零。两个相邻行价之间供给不变，而 $`\ell_c`$ 关于 $`c`$ 非减。因此把时间与比较列数均除以 $`n`$ 就得到式 (2)。有限表的额外扣项 $`\beta b_1/n`$ 可在求上界时略去。反过来，给定有界价格分布，用单调分位点抽取有限行价。即使指定第一阶段最后一行为一，各阈值严格上尾计数的误差也不超过 $`2/n`$，供给误差一致不超过 $`2\sup z/n`$。函数 $`\ell_c(z)`$ 对 $`z`$ 有统一 Lipschitz 常数，故列积分也对 $`c`$ 一致收敛。有限扣项趋零，再按有限表定理构造严格贪心实例。 [固定价格切割及匹配](https://github.com/puzi12138/k-bp-greedy-ratios/blob/cdf882df616f94eb1475fa1c04013dfad5fa475c/proofs/k-bp-finite-branches/three-ordered-profiles.md#1-linear-cuts-for-fixed-prices)

## 匹配轨迹

令 $`s=2(1-v)`$、$`\rho=1-s`$、$`a=v^{-\alpha}`$、$`\eta=2\rho/\alpha`$。在定理的曲率区间内 $`0\le s\le1`$、$`0\le\eta\le1`$。第一阶段取

**(3)**

```math
b_H(t)=
\begin{cases}
a(1-t/2)^\alpha,&0\le t\le s,\\ 1,&s\le t\le1.
\end{cases}
```

第二阶段取价格分布 $`\eta\,\mathrm{Unif}[0,q]+(1-\eta)\delta_0`$，即前 $`\eta`$ 单位时间内由 $`q`$ 线性降至零，随后保持零。若 $`\eta=0`$，第二阶段全为零价。第二阶段价格积分为 $`H_T=q\rho/\alpha`$。

当 $`0\lt c\lt q`$ 时，$`C(c)`$ 中第二阶段供给与列积分的导数分别为 $`-\alpha c\eta/q`$ 和 $`+\alpha c\eta/q`$。第一阶段的各项在此恒定。因此在 $`[0,q]`$ 上 $`C(c)=C(0)=\alpha H`$。在 $`[q,1)`$ 上供给恒定，列积分非减。到 $`c=1`$ 时，第一阶段长度为 $`\rho`$ 的平台退出供给，得到

**(4)**

```math
C(1)=\alpha(H_H-\rho)+\alpha H_T/q=\alpha H .
```

这里 $`H_H=\int z\,d\nu_H(z)`$，最后一步用到 $`H_T=q\rho/\alpha`$。对 $`1\lt c\lt a`$，因 $`c\ge1`$，第二阶段的高度区间已全部计入。又因 $`a\le2^\alpha\lt 1/q`$，有 $`qc\lt 1`$。写 $`c=b_H(t)`$，下降段的价格密度为 $`(2-t)/(\alpha c)`$。第一阶段恰有 $`1-t`$ 单位普通截止质量低于 $`c`$，再加价为一的批量列，其列积分导数为 $`2-t`$，与供给导数抵消。当 $`c\ge a`$ 时供给为零，列积分非减。综上 $`W=\alpha H`$。

由 $`v^{1+\alpha}=\alpha^2`$，可得 $`(1-t/2)^\alpha`$ 在 $`[0,s]`$ 上的积分为 $`2q`$。因此

**(5)**

```math
H=2qa+\rho+q\rho/\alpha=(2v-\alpha)/\alpha^2,\qquad
R=\frac{H+1+\mu W}{H}=1+\alpha-\beta+\frac1H .
```

## 对偶上界

令 $`K=(R-1)/\mu`$、$`d=(1+\alpha)/\alpha`$、$`A=(K+1)/(1+\alpha)`$。取截断高度的概率分布 $`\lambda`$，在零处有原子 $`\lambda_0=(\alpha-qK)/\alpha^2`$，剩余质量放在区间 $`[1,a]`$，累积分布为

**(6)**

```math
L(c)=A-(A-1)(a/c)^d,\qquad 1\le c\le a ,
```

其累积值在 $`(0,1)`$ 上恒定，在 $`a`$ 以后为一。由 $`a^d=1/\alpha^2`$，式 (6) 两端分别为 $`\lambda_0`$ 和一。条件 $`\beta\le\beta_c(\alpha)`$ 等价于 $`K\le\alpha/q`$，于是 $`0\le\lambda_0\le1`$。由 $`A\gt 1`$，区间 $`[1,a]`$ 上的密度非负。

定义

**(7)**

```math
F(z)=\int(\alpha z\,{\bf1}_{\{c\lt z\}}+\ell_c(z))\,d\lambda(c),
\qquad G(z)=F(z)-Kz .
```

当 $`0\le z\le1`$ 时，在正的截断高度用 $`\ell_c(z)\le\alpha z/q`$，得到 $`F(z)\le z[\alpha\lambda_0+\alpha(1-\lambda_0)/q]=Kz`$。若 $`z\le q`$，所有正截断高度都达到 $`z/q`$，取等。当 $`1\le z\le a`$ 时，$`z/q\gt a`$，故

**(8)**

```math
F'(z)=\alpha zL'(z)+(1+\alpha)L(z)-1=K .
```

所以 $`G(z)=G(1)`$。当 $`z\gt a`$ 时 $`F(z)=\alpha z`$，故 $`G`$ 递减。用 $`\lambda`$ 对式 (2) 积分，对任一可行轨迹均有

**(9)**

```math
H+1+\mu W-RH
 \le 1+\mu\left[G(1)+\int\ell_c(1)\,d\lambda(c)\right].
```

匹配轨迹的行价都落在 $`G`$ 的相应取等区间，而 $`\lambda`$ 支撑上的割均满足 $`C(c)=W`$。因此式 (9) 对匹配轨迹取等。由式 (5) 可知其右端为零，从而得到普适上界。

当 $`\beta=\beta_c(\alpha)`$ 时，$`K=\alpha/q`$ 且 $`R=r/q`$。将全部尾价置零使 $`H`$ 减少 $`H_T`$，并使式 (2) 的最小值减少 $`\alpha H_T/q`$。因为 $`1\le c\le a`$ 的割仍取等，其余割仍在它们之上。此时 $`1+\mu W`$ 的减量恰为 $`(R-1)H_T`$，故零尾轨迹保持逆系数，也证明边界上 $`R_2^0=r/q`$。若 $`\beta\lt \beta_c`$，由精确式得 $`R_2^0\le R\lt r/q`$。若 $`\beta\gt \beta_c`$，由于 $`R_2^0`$ 是关于 $`\beta`$ 的仿射函数的上确界，且每条直线斜率均在 $`[-1,0]`$ 内，差 $`r/q-R_2^0`$ 严格递减。这给出正尾区间的完整量词。

当 $`\alpha=2/3,\beta=1/5`$ 时，极限比介于 $`0.35455427102299`$ 与 $`0.35455427102300`$ 之间。脚本用精确有理幂比较检验两个曲率端点及该样例。 [标准库复算脚本](verify-three-label-branch.py)
