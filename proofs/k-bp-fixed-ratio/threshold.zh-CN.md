# 大容量比公式的显式阈值

[完整结论](fixed-ratio.zh-CN.md) · [English](threshold.md) · [单标签尾段的精确条件值](conditional-tail.zh-CN.md) · [两标签在容量充分不等时的精确公式](large-ratio.zh-CN.md) · [曲率 $`(\alpha,\beta)=(0.9,0.2)`$ 的显式阈值](large-certificate.zh-CN.md)

固定 $`0\le\beta\lt \alpha\lt 1`$，设 $`r/q\gt M`$，其中 $`q=1-\alpha`$、$`r=1-\beta`$、$`M=\max_\theta(2-\beta I)/J`$。对 $`0\le\theta\le1`$，记 $`w(\theta)=(1-\theta/2)^\alpha`$、$`I(\theta)=\int_0^\theta w(x)\,dx`$、$`Q(\theta)=(1-\theta)w(\theta)`$、$`J=I+Q`$。另记

```math
c(t)=\frac{1-e^{-\alpha t}}{\alpha},\qquad
c_\alpha=c(1),\qquad
t_0=\frac{-\log q}{\alpha},\qquad
\phi_t(A,B)=\int_0^t\max\{0,B,Ae^{-\alpha x}\}\,dx.
```

对每个 $`z\ge0`$ 的参数对 $`(\theta,z)`$，令 $`A=z-\alpha\min\{Q,z\}`$、$`B=qz`$、$`N(\theta,z)=2-\beta I+rz`$。将损失限制到 $`\alpha z`$ 保持被积函数相同，因为当 $`z\le Q`$ 时常数支始终占优。对实数 $`K\gt 1`$，记 $`t_K=K/(K-1)`$ 及 $`R_K=\max_{\theta,z}N(\theta,z)/(J+\phi_{t_K}(A,B))`$。令 $`R_*`$ 为积分上限为 $`1`$ 时的最大值，其唯一极值点为 $`(\theta_*,z_*)`$，并记 $`D_*=J(\theta_*)+\phi_1(z_*-\alpha Q(\theta_*),qz_*)`$。

下列常数只依赖曲率。

```math
R_{\mathrm{cap}}=\max\left\{M,\max_{0\le\theta\le1}
\frac{2-\beta I+rQ}{J+qQ}\right\},\qquad
Z=\frac{2-2\cdot2^{-\alpha}+2c_\alpha\alpha}{2c_\alpha-r},
\qquad \omega=\frac{2^{-\alpha}}4.
```

有 $`R_{\mathrm{cap}}\lt R_*`$。积分上限为 $`1`$ 时，原商的唯一极值点满足 $`z_*\gt Q(\theta_*)\gt 0`$。它在 $`z=0`$ 与 $`z=Q(\theta)`$ 这两个紧集上的最大值因此与 $`R_*`$ 有严格间隙。

计算 $R_{\mathrm{cap}}$ 的第二项时，试探系数 $R\ge2$ 给出 $2-(\beta+R)I-[R(1+q)-r]Q$ 的最大值。被减去的部分 $(\beta+R)I+[R(1+q)-r]Q$ 的导数符号由 $\beta+R-[R(1+q)-r][1+\alpha(1-\theta)/(2-\theta)]$ 决定，后者随 $\theta$ 递增。因此符号检验所用的角度可以直接取端点或唯一的驻点。

若 $s=K-1$ 满足

```math
s\gt \frac1{t_0-1},\qquad
s\gt \frac{qz_*}{D_*(R_*/R_{\mathrm{cap}}-1)},\qquad
R_*Z\,\frac{s+1}{s^2}\le\omega,\qquad s\gt 2^\alpha Z,
```

则容量比至多为 $K$ 的所有有限容量对的下确界 $\Gamma_{\le K}$ 与固定方向的极限 $\gamma(1,K)$ 均等于 $r/R_K$。最后一个条件可由前一条件推出。例如，以下显式阈值适用于每个 $K\ge K_0$。

```math
a_0=\frac{R_*Z}{\omega},\qquad
K_0=2+\max\left\{\frac1{t_0-1},
\frac{qz_*}{D_*(R_*/R_{\mathrm{cap}}-1)},
\frac{a_0+\sqrt{a_0^2+4a_0}}2,\ 2^\alpha Z\right\}.
```

## 允许选中比较动作的尾段界

对 $A\ge B\ge0$ 与 $t\ge1$，取

$$
V_t(A,B)=\min_{0\le X\le A}\bigl[X+\phi_t(A-X,B-X)\bigr].
$$

设贪心尾段有 $d$ 步，开始时有 $\ell>0$ 个比较动作组成可行集 $D$。令 $W=f(D)$，以前缀 $S_m$ 定义 $L=W-f(D\mid S_m)$，并令 $G$ 为 $D$ 的超模单点值之和。则 $T\ge V_{d/\ell}(W-L+G,qW+G)$。

记还剩 $`u`$ 步、$`v`$ 个比较动作，并记已累计尾段收益 $`Z'`$，其中 $`X'`$ 来自选中 $`D`$ 的步骤。候选比较给下一步收益 $`a`$ 满足 $`va\ge\max(0,A',B')`$，其中 $`A'=W-L+G-\alpha(Z'-X')-X'`$、$`B'=qW+G-X'`$。当 $`u\gt v`$ 时，令 $`Y`$ 为从当前到首次 $`u=v`$ 或 $`v=0`$ 之前，所有尚未发生的命中步的收益之和。使用势函数 $`Y+\phi_{u/v}(A'-Y,B'-Y)`$。命中步使 $`Y,A',B'`$ 均减少 $`a`$，故调整后的参数保持相同，而 $`u/v`$ 增加。若命中使 $`v=0`$ 且 $`u\gt 0`$，候选比较给新状态的 $`A',B'\le0`$。最后一次命中之前 $`Y=a`$，所以旧势恰为 $`a`$，新势取零。

在 $`v\gt 0`$ 的未命中步，$`Y`$ 固定，第一个调整后的参数减少 $`\alpha a`$，积分上限减少 $`1/v`$。对每个 $`u/v\ge1/v`$，积分至多下降 $`a`$。若旧被积函数为常数，由 $`va\ge\max(0,A',B')`$ 即得。其余情形令 $`\widehat A=A'-Y`$、$`\widehat B_+=\max(0,B'-Y)`$、$`\epsilon=1/v`$。只需验证 $`a=\epsilon\widehat A`$，因为继续增加 $`a`$ 所降低的新积分至多为增量乘以 $`1-e^{-\alpha(u/v-\epsilon)}`$。在此测试收益下，新被积函数相对旧被积函数平移 $`\sigma=-\log(1-\alpha\epsilon)/\alpha\ge\epsilon`$。移出的起始区间长度为 $`\sigma`$，损失至多为 $`\epsilon\widehat A+(\sigma-\epsilon)\widehat B_+`$。延长的末端区间长度为 $`\sigma-\epsilon`$，补回至少 $`(\sigma-\epsilon)\widehat B_+`$。进入 $`u\le v`$ 后，用 $`Y=0`$ 的普通尾势。当 $`v\gt 1`$，一个命中步把积分上限从 $`u/v`$ 缩至 $`t'=(u-1)/(v-1)`$，删去长度 $`(1-t')/v`$。势的下降至多为 $`a t'+va(1-t')/v=a`$。当 $`u=v=1`$ 时，旧势至多为 $`a`$。累加各步所得界，并取 $`X`$ 为初始的 $`Y`$，即得所述 $`V_{d/\ell}`$ 界。若这个 $`X`$ 超过最初的 $`A`$ 参数，则这些命中收益本身已至少为 $`V_{d/\ell}`$，因为取 $`X=A`$ 给出 $`V_{d/\ell}\le A`$。

## 求值并化回原积分

取 $1<t<t_0$，故 $c(t)<1$。令 $\tau_t\in(0,t)$ 为 $\tau_t-c(\tau_t)=t-1$ 的根，并记 $b_t=e^{-\alpha\tau_t}>q$。则

$$
V_t(A,B)=
\begin{cases}
\phi_t(A,B),& B\le b_t A,\\
A-(A-B)(b_t-q)/\alpha,& B>b_t A.
\end{cases}
$$

在 $`0\le B\lt A`$ 时，若 $`X\lt B`$，被积函数的指数段长度为 $`\min\{t,\alpha^{-1}\log((A-X)/(B-X))\}`$。若 $`B\le X\lt A`$，该长度为 $`t`$。该长度随 $`X`$ 增大直至达到 $`t`$。指数段长度为 $`\tau`$ 时，待极小化的式子对 $`X`$ 的导数为 $`1-t+\tau-c(\tau)`$，它随 $`\tau`$ 增大。它在 $`\tau=0`$ 时为负，在 $`\tau=t`$ 时为 $`1-c(t)\gt 0`$，并在 $`\tau_t`$ 处为零。若 $`B/A\le b_t`$，极小点 $`X=0`$。其余情形下，极小点为 $`(B-b_t A)/(1-b_t)`$，所得极小值中 $`A,B`$ 的系数为 $`c(\tau_t)`$ 与 $`1-c(\tau_t)`$，代入即得上式。当 $`A=B`$ 时，取 $`X=A`$ 得最小值 $`A`$，上式也涵盖这项情形。

对变分参数 $`A=z-\alpha\min\{Q,z\}`$、$`B=qz`$，若 $`0\le z\le Q`$，极小值为 $`qz`$。当 $`Q\gt 0`$ 时，极小值在 $`[Q,z_c]`$ 上是 $`z`$ 的仿射函数，其中 $`z_c=b_t\alpha Q/(b_t-q)\gt Q`$。当 $`z\ge z_c`$ 时，极小值为 $`\phi_t(A,B)`$。这是因为在 $`z\ge Q`$ 上，$`B/A=qz/(z-\alpha Q)`$ 递减至 $`q`$。两支在 $`z_c`$ 相接。商 $`N/(J+V_t)`$ 在前两个区间分别是 $`z`$ 的线性分式，因此在端点取得最大值。$`z=0,Q`$ 两个端点的商都不超过 $`R_{\mathrm{cap}}`$，而 $`z_c`$ 的商由原积分给出。$`Q=0`$ 时，全域都可用原积分。因此，在 $`t=t_K`$ 时，

```math
R_K\le\max_{\theta,z}\frac{N(\theta,z)}{J+V_{t_K}(A,B)}
\le \max\{R_K,R_{\mathrm{cap}}\}.
```

原不受限问题在极值点的常数支于时间 $`1`$ 前已占优。将极值点代入积分上限 $`t_K`$ 的商，得 $`R_K\ge R_*D_*/(D_*+qz_*/(K-1))`$。阈值的第二个条件因而使上式两端均为 $`R_K`$。

## 在每个有限实例中吸收计数缺额

设首个标签在第 $`m`$ 步满载，另一标签还余 $`d`$ 个名额。取最优解 $`O`$，在尚未赋值的元素上，从 $`O`$ 的未满标签动作中尽量选取至多 $`d`$ 个动作组成 $`D`$。记 $`\ell=|D|`$、$`P=O\setminus D`$。令 $`H^b=\lambda J`$ 为前 $`m`$ 步的历史最小收益之和，角度和尺度沿用前缀比较。令 $`\delta=(m-d+\ell)_+/m`$。加强的前缀比较给出

$$
rh(O)\le\lambda(2-\beta I+rz)+G-\omega\lambda\delta,\qquad
z=W/\lambda,\qquad L\le\alpha\lambda Q .
$$

事实上，$`|P|\le 2m-m\delta`$。对 $`m\ge2`$，可把离散比较在第 $`i+1`$ 步的分母放宽为 $`(2-\delta/2)m-i`$，其最小值至少为 $`m/2+1\ge2`$。试探系数为 $`2\lambda`$ 时，流的终值增加 $`\lambda w(\theta)(\delta/2)/(2-\delta/2)\ge\omega\lambda\delta`$。终值关于系数的 Lipschitz 常数至多为一，故前缀系数至少有这么多改进。若 $`m=1`$ 且 $`\delta=1`$，第一步不等式给 $`C=f(P\mid D)+G_P\le H^b`$，仍得所述缺额。当 $`\delta=0`$ 时，使用通常的前缀界。

若所求下界失效，则 $rh(O)>R_K h(S)\ge2h(S)$。普通尾界给 $T\ge c_\alpha(W-L+G)$，同时 $h(S)\ge H^b+T$。舍去前缀改进项，得到

$$
\lambda(2c_\alpha-r)z
<\lambda(2-2J+2c_\alpha\alpha Q)+(1-2c_\alpha)G
\le\lambda(2-2\cdot2^{-\alpha}+2c_\alpha\alpha).
$$

这里用了 $`J\ge2^{-\alpha}`$、$`Q\le1`$ 与 $`2c_\alpha\gt 1`$，故 $`z\lt Z`$。直接取 $`G=0`$，使用 $`\phi_{t_K}`$ 的指数支，同样可知定义 $`R_K`$ 的商只要至少为 $`M\gt 2`$，就有 $`z\lt Z`$。取 $`z=0`$ 及适当角度可达到 $`M`$。由 $`[0,1]\times[0,Z]`$ 上的连续性，最大值可以取得，且每个极值点都满足 $`z\lt Z`$。

若 $\ell>0$，令 $t=d/\ell$。容量条件给 $d\le Km$，且 $d-\ell\ge(1-\delta)m$，因此

$$
t\ge\frac{K}{K-1+\delta},\qquad
(t_K-t)_+\le \frac{K\delta}{(K-1)^2}.
$$

将 $V_t$ 的极小化区间放宽至全部 $X\ge0$ 保持极小值相同，因为当 $X\ge A$ 时，待极小化的式子等于 $X$。故 $V_t$ 在 $A\ge B\ge0$ 上关于两个参数均不减，并具有一次齐次性。对 $G\ge0$，有 $V_t(A+G,B+G)\ge V_t(A,B)+c_\alpha G$。若 $X\ge G$，从 $X$ 中扣去 $G$，另保留一项成本 $G$。若 $X\le G$，两个参数均增加 $G-X$，积分在首个单位时间至少增加 $c_\alpha(G-X)$。此外 $V_{t_K}(A,B)-V_t(A,B)\le A(t_K-t)_+$。当 $t<t_K$ 时，只需将 $V_t$ 的一个极小点代入较长的尾势。当 $t\ge t_K$ 时，由积分上限的单调性即得。

将这些性质应用到 $`A=z-\alpha\min\{Q,z\}`$、$`B=qz`$，并用 $`W-L\ge\lambda A`$，即得

```math
T\ge\lambda V_{t_K}(A,B)+c_\alpha G
-\lambda z\,\frac{K\delta}{(K-1)^2}.
```

若 $\ell=0$，则 $W=L=G=0$，上式直接成立。合并前缀估计、使用 $V_{t_K}$ 的变分界和尾界，得到

```math
rh(O)-R_Kh(S)
\le (1-R_Kc_\alpha)G+
\lambda\delta\left[R_K z\,\frac{K}{(K-1)^2}-\omega\right]\le0.
```

最后用到 $`R_K\ge M\gt 2`$、$`R_K\le R_*`$、$`z\lt Z`$ 与第三个阈值条件。由此排除任何有限反例，包括 $`\delta=0`$ 的情形。

## 在同一个有限 $K$ 上匹配

对每个极值点 $`(\theta_K,z_K)`$，都有 $`z_K\gt Q(\theta_K)\gt 0`$。当 $`z\le Q`$ 时，商至多为 $`R_{\mathrm{cap}}`$。当 $`Q=0`$ 时，$`\phi_{t_K}\ge c_\alpha z`$，故商至多为 $`\max\{M,r/c_\alpha\}=M`$。由 $`z_K\lt Z`$ 与 $`K-1\gt 2^\alpha Z`$，将两标签构造改成容量 $`(n,\lfloor Kn\rfloor)`$ 时，新增动作的最大单点值趋于 $`z_K/(K-1)\lt 2^{-\alpha}\le w(\theta_K)`$。构造有 $`\ell=\lfloor Kn\rfloor-n`$ 个尾段比较动作，因此原前缀的严格比较保持成立，尾段递推在极限中积分至 $`t_K`$。指定比较分配满足两项容量，原曲率见证也适用。贪心值与该比较值之比趋于 $`r/R_K`$。结合有限下界与固定比例极限的存在性，得到 $`\Gamma_{\le K}=\gamma(1,K)=r/R_K`$。
