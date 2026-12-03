# 近等容量时的精确比

[完整结论](fixed-ratio.zh-CN.md) · [English](near-equality.md) · [等容量处的右导数](derivative.zh-CN.md) · [正超模曲率时的显式标量方程](small-scalar.zh-CN.md) · [曲率 $`(\alpha,\beta)=(0.9,0.2)`$ 下的认证比例区间](small-certificate.zh-CN.md)

固定正尾区内的曲率 $`0\le\beta\lt \alpha\lt 1`$、$`r\gt qM`$，其中 $`q=1-\alpha`$、$`r=1-\beta`$，$`M`$ 为等容量系数。存在只依赖这对曲率的 $`\delta_0\gt 0`$，使以下公式对 $`0\lt \delta\lt \delta_0`$ 成立。对 $`F,U\ge0`$，令 $`Y=Y_\delta(F,U)`$ 为下列方程从 $`y(0)=0`$ 出发在 $`x=1`$ 的终值：

**(S1)**

```math
y'=\max\left\{
\frac{2-y-\alpha F}{2-x},\ \frac{2-(1+\alpha)y}{2-x},\ \frac{2+U-(1+\alpha)y}{2+\delta-x}
\right\}
\qquad(0\le x\le1).
```

当较小容量趋于无穷且较大与较小容量之比趋于 $1+\delta$ 时，最坏近似比的极限为

**(S2)**

```math
\gamma(1,1+\delta)=\frac{r}{R_\delta},\qquad
R_\delta=
\max_{\substack{F\ge0,\ 0\le U\le\delta\\F+U\le Y_\delta(F,U)}}
\frac{2-\beta F+rU}{Y_\delta(F,U)+qU}.
```

极大值点满足 $0<U<\delta$。当 $\beta=0$ 时，还可令极大值点满足 $F+U=Y_\delta(F,U)$。

## 有限贪心轨迹的界

记容量为 $`a\le b`$，$`\delta=b/a-1`$，首个标签满载的步号为 $`m\ge a`$。必要时补入零值元素，使贪心填满容量。尾段只使用剩余标签，步数为 $`d=a+b-m`$，收益为 $`T`$。在最优分配的动作中，挑选尽量多的末标签动作组成 $`D`$，要求其元素在第 $`m`$ 步后尚未分配，且动作数至多为 $`d`$。令 $`P=O\setminus D`$、$`\ell=|D|`$。原两标签计数给出 $`|P|\le2m`$，另有 $`|P|+\ell\le a+b\le(2+\delta)m`$。

对前 $`m`$ 步，置 $`b_i=\min_{j\le i}a_j`$，其中 $`a_j`$ 为实际贪心收益。记 $`H_t=\sum_{i\le t}b_i`$、$`H=H_m`$。第 $`i`$ 个贪心动作在更早的每步均可行，且 $`f`$ 边际递减，因此它的 $`f`$ 收益至多为 $`b_i`$。写 $`g_o=g(\{o\})`$，并记

**(S3)**

```math
W=f(D),\quad G=\sum_{o\in D}g_o,\quad U=W+G,\quad
L_t=W-f(D\mid S_t),\quad L=L_m,\quad
F_0=f(P\mid D),\quad C=F_0+\sum_{o\in P}g_o,\quad
F=\min\{F_0,H-L/\alpha\}.
```

对 $`t\lt m`$，逐一记录 $`P`$ 动作的 $`f`$ 边际。元素尚未分配时在 $`S_t`$ 记录，已分配时在其元素被分配的前一步记录。以 $`X_t`$ 记这些边际之和。每个记录再加该动作的 $`g`$ 单点值，前一种情形至多为 $`b_{t+1}`$，后一种情形在第 $`i\le t`$ 步记录时至多为 $`b_i`$。因为该动作在更早每步均可行，其 $`f`$ 边际只会下降，$`g`$ 边际始终不低于其单点值。若 $`E`$ 是记录过一个 $`P`$ 动作的步号集合，记录和至多为 $`\sum_{i\in E}b_i+(|P|-|E|)b_{t+1}\le H_t+(|P|-t)b_{t+1}`$。保持 $`D`$ 的前缀交换给出 $`F_0-X_t\le\alpha H_t-L_t`$。单点曲率界还给出 $`F_0-X_t\le\alpha F_0`$。由 $`L_{t+1}-L_t\le\alpha b_{t+1}`$，进而有 $`F_0-X_t\le\alpha F`$。最后，$`D`$ 的动作在 $`S_t`$ 均可行，故 $`U-L_t\le\ell b_{t+1}`$。于是

**(S4)**

$$
\begin{aligned}
C&\le H_t+(2m-t)b_{t+1}+\alpha F,\\
C&\le (1+\alpha)H_t+(2m-t)b_{t+1},\\
C+U&\le (1+\alpha)H_t+((2+\delta)m-t)b_{t+1}.
\end{aligned}
$$

另有 $`0\le L\le\alpha W`$、$`F+L/\alpha\le H`$ 和 $`rh(O)\le C-\beta F+U-\beta W`$。真实贪心在第一次满载前可以混用两个标签。上述计数和 (S4) 只用到 $`m\ge a`$，因此涵盖这种轨迹。

以下还需要一个尾段界。若 $`\ell\gt 0`$ 且 $`d\ge(\ell/\alpha)\log(1/q)`$，则 $`T\ge A_0=W-L+G`$。设 $`A_0\gt 0`$，因为 $`A_0=0`$ 时由单调性直接得到结论。设某个尾段前缀的总收益为 $`Z`$，其中 $`X`$ 来自选中的 $`D`$ 动作。令 $`A=A_0-\alpha(Z-X)-X`$、$`D_*=A_0-Z`$，未选中的 $`D`$ 动作数为 $`v`$。只要 $`D_*\gt 0`$，原尾段的边际记账给出 $`v a_{\rm next}\ge A\ge D_*\gt 0`$，故 $`v\gt 0`$。令 $`s=(A-\alpha D_*)/A\in[q,1)`$，其中 $`A-\alpha D_*=q(A_0-X)`$。取非负势函数 $`(v/\alpha)\log(1/s)`$，初值为 $`(\ell/\alpha)\log(1/q)`$。若某步未选中 $`D`$ 动作且 $`D_*`$ 仍为正，$`A-\alpha D_*`$ 不变，$`A`$ 变为原来的至多 $`1-\alpha/v`$ 倍，势函数至少降低一。若选中一个 $`D`$ 动作，则 $`v`$ 减一，且

**(S5)**

$$
s'=\frac{s-q a_{\rm next}/A}{1-a_{\rm next}/A}.
$$

若 $D_*$ 仍为正，则 $v>1$ 且 $s<1-\alpha/v$。(S5) 右端随 $a_{\rm next}/A$ 不减，此步的势下降至少为

**(S6)**

```math
\frac{-\log s+(v-1)\log\!\left(1+\frac{1-q/s}{v-1}\right)}{\alpha}
\ \ge\ -\frac{v}{\alpha}\log(1-\alpha/v)\ \ge\ 1.
```

第一个不等式用到左侧在 $`s\ge q`$ 时递减，而在 $`s=1-\alpha/v`$ 时新比值等于一。若 $`v=1`$，下一步已使 $`Z\ge A_0`$。因此经过 $`d\ge(\ell/\alpha)\log(1/q)`$ 步后，势不可能仍为正。$`\ell=0`$ 时尾界自动成立。

当 $\delta$ 足够小时，长尾界的条件对每个系数 $rh(O)/h(S)\ge M$ 的实例都成立。为证此点，沿任一满足该条件且 $\delta\downarrow0$ 的序列，将 $h(S)$ 归一为一。像等容量证明一样，在前 $a$ 步追踪整个 $O$，把其中的 $2a-t$ 换成 $a+b-t$。同一对数时间比较给出 $rh(O)\le M_\delta H_a$，其中

**(S7)**

```math
w_\delta(x)=(1-x/(2+\delta))^\alpha,\quad
I_\delta(\theta)=\int_0^\theta w_\delta(x)\,dx,\quad
J_\delta(\theta)=I_\delta(\theta)+(1-\theta)w_\delta(\theta),\quad
M_\delta=\max_\theta\frac{2+\delta-\beta I_\delta(\theta)}{J_\delta(\theta)}.
```

因而 $`M_\delta\to M`$、$`H_a\to1`$、$`T\to0`$。普通尾段地板 $`T\ge qW+G`$ 给出 $`U\to0`$。若沿某子序列有 $`|P|/m\le2-\eta`$，其中 $`\eta\gt 0`$，则前缀中尚未放松的计数 $`|P|-t`$ 可换成 $`(2-\eta')m-t`$，其中 $`\eta'=\min(\eta,q/2)`$。按等容量比较的办法，相应对数时间变为 $`\log((2-\eta')/(1-\eta'))\gt \log2`$。各分母至少为 $`2-\eta'\gt 1+\alpha`$，因此 $`m=1`$ 时也可用离散比较。当 $`C=2\lambda`$、$`\lambda=H/J(\theta)`$、$`F=\lambda I(\theta)`$ 时，流在 $`\log2`$ 已达到 $`H`$，当时的导数为 $`\lambda w(\theta)\ge2^{-\alpha}H`$。额外时间至少带来 $`c_\eta H`$ 的收益，其中 $`c_\eta\gt 0`$ 只依赖 $`\alpha,\eta`$。用方程右端关于 $`y`$ 的斜率比较可知，流关于 $`C`$ 的 Lipschitz 常数至多为一。因此 $`C\le2\lambda-c_\eta H`$，得到 $`rh(O)\le M H-c_\eta H+U`$。这与 $`H\ge H_a\to1`$ 及近等容量系数至少为 $`M`$ 矛盾。所以 $`|P|/m\to2`$。再用 $`|P|+\ell\le(2+\delta)a`$ 与 $`m\ge a`$，得 $`\ell/m\to0`$、$`m/a\to1`$，故 $`d/m\to1`$。每条这样的序列最终都满足长尾条件。

## 比较系数的上界

取任一 $`a\to\infty`$、容量比趋于 $`1+\delta`$ 的序列，令 $`\delta`$ 足够小。小于 $`M`$ 的系数已自动受 (S2) 约束，因为 $`U=0`$ 的可行选择给出 $`M`$。其余情形由 (S7) 与尾段地板知，$`\delta`$ 小时 $`U/h(S)`$ 一致很小。由 $`C+U\ge rh(O)`$，可归一为 $`C=2`$，各变量有界。(S4) 在子序列的极限中给出 $`H\ge Y_\delta(F,U)`$。具体地，步长 $`1/m`$ 的前向更新对输入不减，因为 (S4) 的各分母至少为 $`m+1`$。三个更新的最大值也不减，且 Lipschitz 常数至多为一。在有界参数上，(S1) 的向量场满足 Lipschitz 条件，精确解在单步的误差为 $`O(m^{-2})`$。取极限前已有 $`H\ge Y_\delta(F,U)-O(m^{-1})`$。

长尾界与 (S3) 给出上界

**(S8)**

$$
\frac{rh(O)}{h(S)}\ \le\
\frac{2-\beta F+U-\beta L/\alpha}{H+U-L},
\qquad H\ge Y,\qquad 0\le L\le\alpha\min(U,H-F).
$$

上界至少为 $M$ 时，(S8) 的分式随 $L$ 增大，因为导数的符号与分式减去 $\beta/\alpha$ 的符号一致。取 $L=\alpha\min(U,H-F)$ 后，在这个正值范围内，分式随 $H$ 减小。当 $H\le F+U$ 时，分式为 $(2+U-\beta H)/(qH+\alpha F+U)$，当 $H\ge F+U$ 时，只有分母含 $H$。可在上界中取 $H=\max(F,Y)$。(S1) 的分母均为正，当 $y$ 小于各分子零点中的最大值时，方程右端为正，所以解随时间不减。若 $F>Y$，则由于 $y<F$ 时第一支低于第二支，第一支一直未起作用。将 $F$ 降至 $Y$ 保持终值并使上界不减。放松问题可取 $0\le F\le Y$，形式为

**(S9)**

$$
\max\frac{2-\beta F+U-\beta\zeta}{Y+U-\alpha\zeta},
\qquad \zeta=\min(U,Y-F).
$$

接下来证明，小 $`\delta`$ 下的最大值满足 $`\zeta=U`$ 和 $`0\lt U\lt \delta`$。为取得紧性，将变量整体除以 $`2+U`$，取 $`\omega=U/(2+U)\in[0,1]`$、$`f_*=F/(2+U)`$ 和 $`\psi=Y/(2+U)`$。相应的方程有有界解，且单用第三支的解已给 $`\psi`$ 一致的正下界。可行域 $`0\le f_*\le\psi`$ 紧，包含 $`\omega=1`$ 的极限点。当 $`\delta=0`$ 时，第三支不低于第二支，方程的驱动项为一，截断量为 $`f_*+\omega/\alpha`$。按等容量比较，将此截断量限在终值 $`\psi`$ 以下。令 $`\zeta_*=\min(\omega,\psi-f_*)`$，则除以 $`2+U`$ 后的分子满足

**(S10)**

```math
1-\beta(f_*+\zeta_*)\ \le\ M\psi+\frac{\beta}{\alpha}(\omega-\alpha\zeta_*).
```

这是因为等容量界给出 $`1-\beta\min(f_*+\omega/\alpha,\psi)\le M\psi`$，而最小值所取的量至多比 $`f_*+\zeta_*`$ 大 $`\omega/\alpha-\zeta_*`$。若 $`\omega\gt 0`$，则 $`\omega-\alpha\zeta_*\ge q\omega\gt 0`$，且 $`\beta/\alpha\lt M`$，所以分式严格小于 $`M`$。$`\omega=0`$ 时，唯一的最优截断量为 $`F=I(\theta_*)`$，对应 $`Y=J(\theta_*)`$，其中 $`\theta_*`$ 为等容量分式的最大点。$`\beta=0`$ 时，由于已规定 $`F\le Y`$，这等价于 $`F=Y=I(1)`$。由连续性和紧性，沿任何 $`\delta\downarrow0`$ 的放松问题极大值点序列，都有 $`U\to0`$、$`F\to I(\theta_*)`$、$`Y\to J(\theta_*)`$。

当 $`\beta\gt 0`$ 时，$`\theta_*\lt 1`$，且 $`J(\theta_*)-I(\theta_*)\gt 0`$。因此 $`\delta`$ 足够小时，每个极大值点都满足 $`F+U\lt Y`$。当 $`\beta=0`$ 时，在固定而充分小的 $`U`$ 下，由 $`Y-F-U`$ 连续且随 $`F`$ 严格递减，方程 $`F+U=Y`$ 有唯一解。在该解以下，分母 $`Y+qU`$ 随 $`F`$ 不增。在其上方，分母 $`qY+\alpha F+U`$ 严格递增。为证后者，利用 (S1) 各分支随 $`y`$ 不增，比较向量场得 $`Y(F+\Delta,U)\ge Y(F,U)-\alpha(\log 2)\Delta`$，其中 $`\Delta\ge0`$。所以 $`\beta=0`$ 时可取满足 $`F+U=Y`$ 的极大值点。在两种情形中，(S9) 化为 (S2) 的分式，暂时仍可能有 $`U\gt \delta`$。

以 $`A,B,D`$ 记 (S1) 的第一、第二、第三支。$`A`$ 一旦领先，就让 $`y`$ 按常斜率 $`p`$ 增长。沿该直线，它相对 $`B,D`$ 的优势只会扩大，因为比较的符号分别与 $`y-F`$ 和 $`\alpha(y-F)-U+\delta p`$ 的符号一致。因此 $`A`$ 是最后一段。若 $`U\ge\delta`$，则从 $`x=0`$ 到 $`A`$ 接管前均有 $`D`$ 领先于 $`B`$，因为 $`D`$ 的斜率从 $`(2+U)/(2+\delta)\le U/\delta`$ 开始递减。沿 $`D`$ 支，$`A-D`$ 与 $`\alpha(y-F)-U+\delta p`$ 同号，后者的导数为 $`\alpha p(2-x)/(2+\delta-x)\gt 0`$。因此切换若发生，时刻唯一。记切换时刻为 $`t`$，若 $`A`$ 始终未出现则取 $`t=1`$。发生切换时，令 $`s=1-t`$、$`c=2-t`$、$`v=y(t)`$、$`p=y'(t)`$，有

**(S11)**

$$
F=v-\frac{U-\delta p}{\alpha},\qquad Y=v+sp.
$$

当 $`\beta\gt 0`$ 时，切换时刻趋于 $`\theta_*\in(0,1)`$，所以 $`\delta`$ 足够小时它位于区间内部。保持 $`t`$ 不变，让 $`U`$ 变化。在起初的 $`D`$ 流中，$`v,p`$ 与 $`2+U`$ 成正比。故可写成 $`F=(2+U)e-U/\alpha`$、$`Y=(2+U)j`$，其中 $`e,j`$ 由 $`t,\delta`$ 确定。比较系数为

**(S12)**

$$
\frac{(2+U)(1-\beta e)+(\beta q/\alpha)U}{(2+U)j+qU}.
$$

分子分母同除以 $2+U$ 后可见，当分式大于 $\beta/\alpha$ 时，其导数严格为负。小幅改变参数时保持 $F+U<Y$，因此极大值点不能有 $U>\delta$。

当 $\beta=0$ 时，沿 $F+U=Y$ 改变 $U$。若出现 $A$，终值灵敏度为固定 $F$ 时 $Y_U=v/[(2+U)c]$，固定 $U$ 时 $Y_F=-\alpha s/c$。这可从 $A$ 传播切换点的初始值变化得到。切换时两支相等，所以 $t$ 的导数项相消。由 $F+U=Y$ 和 (S11) 得 $(\delta-\alpha s)p=qU$，进而有全导数

**(S13)**

$$
(2+U)\frac{dY}{dU}=\frac{v+\alpha s(2+U)}{c+\alpha s},\qquad
Y-(2+U)\frac{dY}{dU}=\frac{2qs}{c+\alpha s}.
$$

因此 $(2+U)/(Y+qU)$ 的导数严格为负。若 $A$ 始终不出现，则 $Y$ 与 $2+U$ 成正比，导数的符号相同。两种情况在 $t=1$ 时的导数一致。

在 $`U=\delta`$ 处，左导数也满足上述严格符号。当 $`U\lt \delta`$ 且接近 $`\delta`$ 时，$`D`$ 段从 $`x_0=2(1-(U/\delta)^{1/\alpha})`$ 开始，之前是驱动项为 $`C=2`$ 的 $`B`$ 解 $`I(x)`$。在 $`D`$ 的显式解中，对起始时刻的导数在 $`x_0=0,\ U=\delta`$ 时为零，因为两支在此相等。所需导数在 $`U=\delta`$ 两侧一致。若有 $`A`$ 切换，则同理由切换时两支相等得到终值导数一致。两种曲率情形均不能取 $`U=\delta`$。最后，$`U=0`$ 给出 $`M`$，此前的轻尾构造在 $`r\gt qM`$ 时可严格超过它。所以 (S9) 恰是 (S2) 的最大值。

## 达到方程终值的构造

取 (S2) 的极大值点。此时 $`0\lt U\lt \delta`$，且 $`\delta`$ 足够小时 $`F\gt 0`$。为保留离散取整的余量，必要时可把 $`F`$ 减去任意小的正量，使 $`F+U\lt Y`$。$`A`$ 开始前，$`B`$ 的价格为 $`w(x)`$，直至它下降到 $`u=U/\delta\lt 1`$。若到达 $`u`$，则由 $`D`$ 接管，价格的导数为 $`-\alpha p/(2+\delta-x)`$。$`D`$ 中降价较慢，因此这些价格均至少为 $`w(x)\ge 2^{-\alpha}\gt q`$。$`A`$ 必在某个 $`t\lt 1`$ 开始。否则在 $`x=1`$，$`Y-F\ge U\gt 0`$ 给出 $`A\gt B`$。若当时由价格为 $`p`$ 的 $`D`$ 支决定，则有 $`\alpha(Y-F)-U+\delta p\ge -q U+\delta p\gt 0`$，故当时也有 $`A\gt D`$。切换时新比较动作已分担的损失为 $`L_{\rm sw}=\max(0,U-\delta p)`$。由 $`p\gt q u`$，其至多为 $`\alpha U`$。其余共享覆盖均给主比较动作，切换时两支相等给出该部分为 $`\alpha y(t)-L_{\rm sw}=\alpha F`$。余下前缀可向新比较动作提供 $`\alpha(Y-y(t))`$ 的共享覆盖，而 $`F+U\le Y`$ 恰保证覆盖总损失能增至 $`\alpha U`$。

取实际容量 $n,b$，其中 $b/n\to1+\delta$，让 $n$ 为较小容量。令 $\ell=b-n$。使用等容量构造的 $n$ 个贪心动作 $(u_i,1)$ 与 $2n$ 个主比较动作 $(u_i,2),(v_i,1)$，每个主比较动作的初始价格均为一。另在不同的新元素上设置 $\ell$ 个标签 2 的比较动作，初始价格均为 $U n/\ell$。在冻结前的每步，用当时最高价格的 $\alpha$ 倍作为两两共享资源，压低尚未阻断的比较动作的价格。先降低价格较高的一组，若两组价格相同就一起均摊。第 $i$ 步过后，尚未阻断的主组有 $2n-i$ 项，新组有 $\ell$ 项。若仅主组接受共享，则下一价格为当前价格乘 $1-\alpha/(2n-i)$。两组价格相同后，因子变为 $1-\alpha/(2n+\ell-i)$。在穿越的那一步，可把当步预算分到两组，使它们价格恰好相等而不反转高低。

在 $\lfloor tn\rfloor$ 步后冻结主组价格。剩余行只给新组分配恰好足以使其损失达到 $\alpha U n$ 的共享覆盖。每份资源只由对应的贪心动作和比较动作共享。两个乘积递推收敛到 $B,D$ 的价格曲线，至多有一个穿越步，冻结部分对应 $A$ 流。特别地，主组共享损失除以 $n$ 趋于 $\alpha F$。对 $F$ 作微小扰动后有严格预算余量，所以充分大的有限实例都可使新组达到上述目标。为每个贪心动作加私有覆盖，使其单点值为当时的价格再加大小 $o(1)$ 的严格递减奖励。每行共享量至多是其单点值的 $\alpha$ 倍。每个主比较动作的覆盖单点值设为其共享损失除以 $\alpha$，与一的差作为 $g_w$ 中的互补权。由于所有前缀价格大于 $q$，这些互补权为正。每个新比较动作取覆盖单点 $U n/\ell$，互补权为零，其私有覆盖为 $qU n/\ell$。

贪心使用指定动作填满标签 1。此后主比较动作均不可行，新比较动作的剩余总收益为 $qUn$，且都能在标签 2 被选中。比较分配可放入所有 $2n$ 个主比较动作与 $\ell$ 个新比较动作。互补项只扣去有界的最大权修正。指定比较值乘 $r$ 再除以 $n$ 趋于 $2-\beta F+rU$，贪心值除以 $n$ 趋于 $Y+qU$。新比较动作可在相容的前缀背景中恰失去其单点值的 $\alpha$ 倍，给出实际曲率 $\alpha$。第一个同元素比较动作仍有单位互补权，再取一个相容且权重为正的主比较动作，给出实际曲率 $\beta$。私有奖励使前缀指定选择严格，尾部平局保持同一收益。最后令取整时引入的扰动趋零，即完成 (S2) 的匹配证明。
