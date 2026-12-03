# 三标签等容量两档失效后的精确分支

[English](post-facet-general.md) · **简体中文**

设三个标签的容量均为 $`n\ge3`$，实际曲率为 $`0\le\beta\lt \alpha\lt 1`$，贪心按最大可行边际选取动作。记 $`q=1-\alpha`$、$`r=1-\beta`$、$`\mu=1-\beta/\alpha`$。令 $`\Gamma_{3,n}`$ 为给定容量下贪心收益与正最优值之比的下确界。有限截止定理的下界适用于任意平局规则，规划可行点可由原容量和原实际曲率的严格贪心实例逼近。[有限截止定理](../k-bp-fixed-n-directions/serial.md)

## 精确分支及适用域

定义

**(1)**

```math
\begin{gathered}
\delta=\frac{\alpha}{2n},\qquad s=1-\delta,\qquad T=q[1+(n-1)\delta],\\ b^*=(1,\underbrace{s,\ldots,s}_{n-1},q,\underbrace{qs,\ldots,qs}_{n-2},qT),\\ H_*=1+(n-1)s+q+(n-2)qs+qT,\\ W_*=(2n-1)\delta+\alpha[1+(n-2)s+T],\\ R=\frac{H_*+ns-\beta+\mu W_*}{H_*}.
\end{gathered}
```

计算系数

**(2)**

```math
\begin{gathered}
S=q(R-1+\mu),\qquad \lambda_3=\mu-S,\qquad a=1-R-S+\alpha\lambda_3,\\ \lambda_2=-\frac{(n-1)a+n(1-S)}{2n},\qquad
\lambda_1=S-\lambda_2,\qquad d=nq\lambda_3-\lambda_2.
\end{gathered}
```

则

**(3)**

```math
\boxed{\displaystyle
\Gamma_{3,n}=r/R
\quad\Longleftrightarrow\quad
\lambda_2\ge0,\quad\lambda_3\ge0,\quad
0\le d\le\lambda_1,\quad a+2n\lambda_2\le0 .}
```

若 (3) 失效，真实最坏比严格小于 $`r/R`$。固定 $`n,\alpha`$ 时，$`R`$ 和 (2) 的每个系数都是关于 $`\beta`$ 的仿射函数，故沿 $`\beta`$ 轴的适用域由显式半直线与 $`[0,\alpha)`$ 相交给出。

对 $`n=3,\alpha=9/10`$，适用域恰为 $`0\le\beta\le63/248`$，在此区间

**(4)**

```math
\Gamma_{3,3}=\frac{4347(1-\beta)}{10(1197-572\beta)} .
```

特别地，$`(\alpha,\beta)=(9/10,1/5)`$ 时精确值为 $`8694/27065`$。

## 活跃割与匹配表

截止表在每个步骤 $`1,\ldots,2n`$ 各有一个比较列，另有 $`n`$ 列在第 $`n`$ 步截止。给定任意非负非增价格 $`b`$，令 $`p_o=b_{d_o}`$、$`H=\sum_i b_i`$，记 $`C_j`$ 为第 $`j`$ 步的割。固定价格下，乘 $`r`$ 后的最大比较值为

**(5)**

```math
C_j=\alpha\sum_{i\lt j}b_i+\sum_o\min\{(b_j-p_o)_+,\,\alpha p_o/q\},\qquad
W=\min_j C_j,\qquad
V=H+nb_n-\beta b_1+\mu W.
```

在第 $`j`$ 步，割给出的上界是较早行供给与各区间 $`[p_o,p_o/q]`$ 中不超过高度 $`b_j`$ 的总长度之和。取最低的 $`W`$ 单位长度，便在每个区间选出一个起始段。按高度从高到低分配给依时间排序的各行。每个割保证所有严格高于 $`b_j`$ 的被选长度在第 $`j`$ 步前获得足额覆盖。对一个列的截止步，这包含该列除零测度端点以外的全部所需长度。令 $`x_o`$ 为所选长度除以 $`\alpha`$，调整互补单点值使剩余报价为 $`p_o`$，即得到 (5)。首列取 $`y=b_1`$，所以最大单点扣项恰为 $`\beta b_1`$。[固定价格消元](../k-bp-three-two-level.md#1-eliminating-shared-weights-at-fixed-prices)

在 $`b^*`$ 处有 $`q\lt T\lt s\lt 1`$。其中 $`s-T=\alpha-\delta[1+(n-1)q]\gt 0`$。活跃割恰是 $`1,2,n+1`$。前两个割分别为 $`(2n-1)\delta+\alpha[1+(n-2)s+T]`$ 和 $`\alpha+(s-q)+(n-2)\alpha s+\alpha T`$，由 $`2n\delta=\alpha`$ 得到相等。第 $`n+1`$ 步的割为

```math
\alpha[1+(n-1)s]+(n-2)q\delta+q(1-T)=W_*.
```

当 $`3\le j\le n`$ 时，割的余量为 $`\alpha(j-2)s`$。第 $`n+2`$ 步的余量为 $`q[\alpha-(n-1)\delta]\gt 0`$，其后直至第 $`2n-1`$ 步，每一步的割再增加 $`\alpha qs`$。最后一割的余量为

**(6)**

```math
C_{2n}(b^*)-W_*
=q[(n-2)(\alpha s-\delta)+T-q]\gt 0.
```

共享量也可直接分配。首行给其他 $`2n-1`$ 个早期列和首个尾列各 $`\delta`$，早期列此后停在其最终价格。尾列取纯覆盖单点 $`1,s,\ldots,s,T`$。从第 $`2,\ldots,n`$ 行分别为首个尾列补 $`\alpha-\delta`$，为每个中间尾列补 $`s-q`$，为最后一列补 $`T-q`$。所需量合计 $`(n-1)\alpha s`$，等于剩余早期行供给。第 $`n+1`$ 行为仍可行的 $`n-1`$ 个尾列各支付 $`q\delta`$，用量至多 $`\alpha q`$。最后一列还需 $`q(s-T)`$，由 $`T\gt qs`$ 可知之后 $`n-2`$ 个中间行的供给足以支付。首个早期列取 $`x=0,y=1`$，其余早期列均取 $`x=\delta/\alpha,y=1-\delta/\alpha`$。这满足每列曲率预算和竞争时报价约束。有限截止定理用两动作共享覆盖实现该表，再用趋零的递减奖励和独立曲率见证处理严格性。比较指派确实可在每标签容量为 $`n`$ 时同时选择，得到 (1)。

## 证书及必要性

写 $`X=b_1`$、$`E=b_n`$、$`U=b_{n+1}`$、$`Q=\sum_{j=n+2}^{2n-1} b_j`$、$`Y=b_{2n}`$、$`A=\sum_{i=1}^n b_i`$。从 (5) 的各个最小值取相应的一支，得到三个活跃割的线性上界

**(7)**

```math
\begin{gathered}
L_1^{\rm cap}=2nX-A-nE+\frac{\alpha}{q}(U+Q+Y),\\ L_1^{\rm lin}=2nX-A-nE+X-U+\frac{\alpha}{q}(Q+Y),\\ L_2=(1+\alpha)X-A-nE+2n b_2-U+\frac{\alpha}{q}(Q+Y),\\ L_3=\alpha A+(n-1)U-Q-Y .
\end{gathered}
```

前两个上界都对应 $`C_1`$。在 $`b^*`$ 处，首个尾列的两支相交。第 2 步每个中间尾列的两支相交。若对其中截止在第 $`j`$ 步的一列将上限项换为另一支，$`L_2`$ 增加 $`b_2-b_j/q`$。这些线性形式在 $`b^*`$ 都取等。

若 (3) 成立，用 $`(\lambda_1-d)L_1^{\rm cap}+dL_1^{\rm lin}+\lambda_2 L_2+\lambda_3 L_3`$ 控制 $`\mu W`$。这些非负权重之和为 $`\mu`$。将该式代入 $`F=V-RH`$。$`Q,Y`$ 的共同系数为 $`1-R+\alpha S/q-\lambda_3=0`$，$`U`$ 的系数为 $`n\lambda_3-(\lambda_2+d)/q=0`$。$`A`$ 的系数为 $`a`$。$`b_2,\ldots,b_n`$ 共同变化的系数为 $`(n-1)a+n(1-S)+2n\lambda_2=0`$。将 $`X`$ 从 $`A`$ 分开，其系数也为零，因为所用上界在 $`b^*`$ 紧且 $`F(b^*)=0`$。余下的估计为

**(8)**

```math
F\le a\sum_{i=2}^n(b_i-b_n)+2n\lambda_2(b_2-b_n)\le0.
```

末步用到 $`a+2n\lambda_2\le0`$、$`\lambda_2\ge0`$ 以及 $`\sum_{i=2}^n(b_i-b_n)\ge b_2-b_n`$。下界因此成立于每个价格向量和贪心平局规则。已有匹配表给出反向界。

为证必要性，设 $`b^*`$ 最大化 $`V/H`$。沿任一可行方向充分小地移动，$`F`$ 的方向导数为 (5) 的有限个活跃线性形式的方向导数取最小值。最优性要求这一最小值在切锥上非正。在线性规划中最大化一个受全部这些方向导数约束的标量，最优值为零。由对偶得到活跃线性形式的非负组合，割权重之和为 $`\mu`$，该组合对 $`F`$ 在切锥上给出非正上界。

按割 $`1,2,n+1`$ 分组，令各组权重为 $`\lambda_1,\lambda_2,\lambda_3`$，割 1 取 $`L_1^{\rm lin}`$ 的权重为 $`d`$。割 2 起初还允许 $`d_j(b_2-b_j/q)`$ 项，其中 $`n+2\le j\le2n-1`$ 且 $`d_j\ge0`$。$`Y`$ 可以独立向上或向下扰动，故其系数为零，给出 $`S=q(R-1+\mu)`$。中间尾价也可整体双向扰动，此时系数之和为 $`-\sum_j d_j/q=0`$，所以全部 $`d_j=0`$。$`U`$ 和早期平台整体的双向扰动给出 (2) 的其余恒等式。单独提高 $`b_2`$ 也是可行方向，故 $`a+2n\lambda_2\le0`$，得到 (3)。若 (3) 失效，存在方向导数严格为正的可行方向，有限截止定理可以实现改进后的比较系数。

## 严格适用域内的全部最优价格

若 (3) 的每个不等式均严格成立，则归一化 $`b_1=1`$ 后，全部最优价格恰为

**(8a)**

```math
\begin{gathered}
b=(1,\underbrace{s,\ldots,s}_{n-1},q,q\zeta_2,\ldots,q\zeta_n),\\ s\ge \zeta_2\ge\cdots\ge\zeta_n,\qquad
\sum_{j=2}^n\zeta_j=(n-2)s+T,\qquad
\zeta_2\ge1-\frac{\alpha}{n-1}.
\end{gathered}
```

(8) 取等迫使 $`b_2=\cdots=b_n`$。割 1 的两个线性形式都有正权重，故 $`U=q`$。前两个割必相等。将这些价格代入，其线性形式之差为 $`2n(1-b_2)-\alpha`$，故 $`b_2=s`$。割 2 上界的每个上限项必须取等，给出 $`\zeta_j\le s`$。割 $`1,n+1`$ 相等决定了 (8a) 的总和。由总和与上界还可得 $`\zeta_n\ge T\gt q`$。

反过来，在这些价格下，前 $`n+1`$ 个割均达到或超过割 $`1,2,n+1`$ 的共同值。对 $`2\le k\le n`$，割 $`n+k`$ 相对割 $`n+1`$ 的余量除以 $`q`$ 为

**(8b)**

```math
\Delta_k=\alpha-(n-1)+(1+\alpha)\sum_{j=2}^{k-1}\zeta_j
                 +(n-k+1)\zeta_k .
```

这里 $`\zeta_j\ge T\gt q`$，所以每个仍可行的尾列均取线性项。(8a) 对 $`\zeta_2`$ 的要求恰为 $`\Delta_2\ge0`$。当 $`k\ge3`$，设 $`e_j=s-\zeta_j`$。这些缺额非减，总和为 $`s-T`$，故 $`\sum_{j=2}^{k-1}e_j+(n-k+1)e_k\le s-T`$。代回得

**(8c)**

```math
\Delta_k\ge \delta[1-(n-1)\alpha]+\alpha\sum_{j=2}^{k-1}\zeta_j
\ge \alpha\left[1+\frac1{2n}-\alpha\left(\frac{n-1}{2n}+\frac1{n-1}\right)\right]\gt 0 .
```

最后一步用 $`n\ge3`$ 与 $`(n-1)/(2n)+1/(n-1)\lt 1`$。因此 (8a) 对所有最优价格给出了充要条件。对 $`n=3,\alpha=9/10`$ 和 $`0\le\beta\lt 63/248`$，末两个归一价格为 $`q\zeta_2,q(49/50-\zeta_2)`$，其中 $`11/20\le\zeta_2\le17/20`$。

## 与两档最优域的衔接

令 $`R_0=(2+r-\beta/n)/(1+q)`$ 为两档系数。用 (2) 的代数权重组合 (7)，并加上 $`H+nb_n-\beta b_1-RH`$，所有满足第 $`2,\ldots,n`$ 行同价的向量都使此式为零，成立与否只取决于代数系数消去。在 $`b=(1,\ldots,1,q,\ldots,q)`$ 处，割 2 上界的余量为 $`\alpha`$，其余上界取等。因此

**(9)**

```math
R-R_0=\frac{\alpha\lambda_2}{n(1+q)} .
```

令 $`B_0=1+(R_0-1)/\mu`$。公开的两档判据考察 $`t_0=\max(qB_0,1-B_0/n,0)`$ 和

```math
P(t)=(n-1)[R_0-1-\mu\alpha+\mu(1+\alpha)t]+n(\mu t-1).
```

若把 (2) 中确定 $`\lambda_2`$ 的 $`R`$ 换成 $`R_0`$，得到 $`P(qB_0)/(2n)`$。原式关于 $`R`$ 的斜率为

```math
m=\frac{(n-1)[1+(1+\alpha)q]+nq}{2n}\lt \frac32 .
```

结合 (9) 得 $`[1-m\alpha/(n(1+q))]\lambda_2=P(qB_0)/(2n)`$，两者同号。考虑 $`0\lt \beta\lt \alpha`$ 的边界点，且满足

**(10)**

```math
\max(1-B_0/n,0)\lt  qB_0\lt 1,\qquad P(qB_0)=0,
```

此时 $`\lambda_2=0`$，(3) 的其他不等式均严格。其中 $`S=\mu qB_0`$、$`\lambda_3=\mu(1-qB_0)\gt 0`$，且 $`qB_0\gt 1-B_0/n`$ 给出 $`0\lt d=nq\lambda_3\lt S=\lambda_1`$。另有 $`a=-n(1-S)/(n-1)\lt 0`$。在固定 $`\alpha`$ 下，$`P(qB_0)`$ 随 $`\mu`$ 严格增加。因此将 $`\beta`$ 略微减小，便得到 $`\lambda_2\gt 0`$，其余严格不等式保持。在 (10) 对应的边界上，这是两档失效后首先出现的精确分支。[两档判据和曲率投影](../k-bp-three-two-level.md#4-the-curvature-threshold-and-a-strict-drop-from-two-labels)

每个 $`n\ge3`$ 都存在这样的边界。取 $`q`$ 略小于 $`1/(n+1)`$。在 $`\mu_{\min}=q(n-\alpha)/[\alpha(n-q)]`$ 处，公开判据给出 $`qB_0=1`$ 以及 $`P(1)\lt 0`$。$`P(qB_0)`$ 是随 $`\mu`$ 严格增加的仿射函数，唯一零点略大于 $`\mu_{\min}`$，且在 $`q`$ 趋于 $`1/(n+1)`$ 时趋于 $`n/(n^2+n-1)\in(0,1)`$。由于 $`qB_0`$ 随 $`\mu`$ 严格递减，该零点处 $`qB_0`$ 略小于 1 且严格大于 $`1-B_0/n`$。因此 (10) 满足，(3) 在与两档区相邻的开区域成立。

对 $`n=3,\alpha=9/10`$，直接代入得 $`s=17/20`$、$`T=13/100`$ 和

```math
\begin{gathered}
\lambda_2=\frac{20(63-248\beta)}{13041},\qquad
\lambda_3=\frac{25(126-151\beta)}{4347},\\ d=\frac{25(125\beta+126)}{26082},\qquad
\lambda_1-d=\frac{155\beta+504}{8694},\qquad
-a-6\lambda_2=\frac{5(2617\beta+1386)}{8694}.
\end{gathered}
```

除 $`\lambda_2`$ 的不等式外，其余不等式在 $`[0,63/248]`$ 均严格，由此得到 (4) 及该价格分支的精确适用区间。
