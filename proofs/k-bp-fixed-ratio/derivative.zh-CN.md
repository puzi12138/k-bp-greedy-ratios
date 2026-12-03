# 等容量处的右导数

[完整结论](fixed-ratio.zh-CN.md) · [English](derivative.md) · [近等容量时的精确比](near-equality.zh-CN.md) · [正超模曲率时的显式标量方程](small-scalar.zh-CN.md)

设 $`0\le\beta\lt \alpha\lt 1`$。令 $`q=1-\alpha`$、$`r=1-\beta`$、$`w(x)=(1-x/2)^\alpha`$、$`I(\theta)=\int_0^\theta w(x)\,dx`$、$`Q(\theta)=(1-\theta)w(\theta)`$ 及 $`J=I+Q`$。记 $`\gamma_\rho`$ 为两个正容量按比例 $`(1,\rho)`$ 增长时的极限最坏贪心比，其中 $`\rho\ge1`$。设 $`R(\rho)=r/\gamma_\rho`$，并令

$$
M=R(1)=\max_{0\le\theta\le1}\frac{2-\beta I(\theta)}{J(\theta)},\qquad
\theta_*=\mathop{\rm argmax}_{0\le\theta\le1}\frac{2-\beta I(\theta)}{J(\theta)},\qquad
D_0=r-qM .
$$

假设 $`D_0\gt 0`$。定义 $`\theta_*`$ 的最大点唯一。当 $`\beta\gt 0`$ 时 $`\theta_*\in(0,1)`$，当 $`\beta=0`$ 时 $`\theta_*=1`$。定义

```math
z_*=\left[1-\frac{(1+\alpha)(2-\theta_*)D_0}{M}\right]^{1/(1+\alpha)},\qquad
\mathcal S=\frac{M w(\theta_*)}{2-\theta_*}(1-z_*).
```

则当 $d\downarrow0$ 时，

**(E1)**

```math
R(1+d)=M+\frac{\mathcal S}{J(\theta_*)}d+o(d),\qquad
\gamma_{1+d}=\frac rM-\frac{r\mathcal S}{M^2J(\theta_*)}d+o(d).
```

对 $`(\alpha,\beta)=(0.9,0.2)`$，(E1) 中两个斜率的绝对值约为 $`0.489520108685`$ 和 $`0.067847918432`$。$`\gamma_{1+d}`$ 中的容量极限在固定正数 $`d`$ 时先取，然后令 $`d\downarrow0`$。

## 选出新增的比较动作

设有限容量为 $(a,b)$ 且 $a\le b$，在有限证明中记 $d=(b-a)/a$。补入零值元素，使贪心和最优分配均可填满容量。贪心在前 $a$ 步可选择任意标签。从最优分配 $O$ 出发维护包含当前贪心前缀的可行混合分配。若要容纳一个新贪心动作，先删除同元素的冲突动作，再在需要时删除所选标签中位于前缀之外的一个动作。若贪心动作已在混合分配中，则保留它。每个原最优动作在删除或保留时记账。每个双记账步骤从每个标签各记一个原比较动作，因此这类步骤至多有 $a$ 个。若前 $a$ 步有 $j$ 次双记账，则已记动作至多有 $a+j$ 个。余下至少有 $b-j$ 个动作在之后记账，而之后的双记账步骤至多有 $a-j$ 个。因此至少有 $b-a$ 个不同的后续步骤会记账。

从其中 $`\ell=b-a`$ 个不同的后续记账步各取一个最优动作，构成 $`D`$，并令 $`P=O\setminus D`$。于是 $`|P|=2a`$。第 $`a`$ 步后，尚未记账的动作仍在混合分配中，所以 $`D`$ 中所有元素均尚未被贪心分配。令 $`W=f(D)`$、$`G=\sum_{o\in D}g(\{o\})`$，记 $`T`$ 为第 $`a`$ 步之后的贪心收益。每个选入 $`D`$ 的动作在对应的记账步前可行，边际至少为 $`q f(\{o\})+g(\{o\})`$。这些记账步互异，故 $`T\ge qW+G`$。

对前 $`a`$ 步，令 $`b_i`$ 为截至第 $`i`$ 步的实际贪心收益最小值，$`S_t`$ 为贪心前缀，$`H_t=\sum_{i=1}^t b_i`$，并令 $`H=H_a`$。第 $`i`$ 步贪心的 $`f`$ 收益至多为 $`b_i`$，因为其动作在所有较早前缀都可行。设 $`F=f(O)-W`$、$`C=F+\sum_{o\in P}g(\{o\})`$、$`L_t=W-f(D\mid S_t)`$。对 $`t\lt a`$，逐个记录 $`P`$ 动作的 $`f`$ 边际。如果该动作的元素在前 $`t`$ 步已分配，就在分配前记录，否则在 $`S_t`$ 记录。第 $`i`$ 步记录的 $`f`$ 边际加 $`g`$ 单点值至多为 $`b_i`$，因为该动作直到第 $`i`$ 步均可行，而且 $`f`$ 边际不增。对在 $`S_t`$ 记录的动作作同样比较，记账总价便至多为 $`H_t+(2a-t)b_{t+1}`$。若某个早期贪心步没有分配 $`P`$ 中的元素，该步的 $`b_i\ge b_{t+1}`$ 可以补足一项额外比较。

记 $X_t$ 为所记录的 $f$ 边际总和。单点曲率界给出 $X_t\ge qF$。为作条件交换，从 $O$ 出发依次纳入前 $t$ 个贪心动作，并始终保留 $D$。若需插入，只在存在冲突时删除同元素动作。每次删除的损失至多为相应的 $f$ 记账边际，每次插入的收益至少为该步贪心 $f$ 收益的 $q$ 倍。保留动作的边际在指定前缀的 $f$ 收益和 $X_t$ 中各计一次。最终剩余的 $P$ 动作相对 $S_t\cup D$ 的增益至多为其 $f$ 记账边际。由于 $f(S_t\cup D)=f(S_t)+W-L_t$，求和得到 $F\le X_t+\alpha H_t-L_t$。在 $S_t$ 对 $D$ 的各候选价格求和，还得到 $W-L_t+G\le\ell b_{t+1}$。因此

**(E2)**

```math
C\le H_t+(2a-t)b_{t+1}+\min\{\alpha F,\alpha H_t-L_t\},
\qquad W+G-L_t\le\ell b_{t+1}.
```

对 $g$ 应用曲率上界得 $r h(O)\le C-\beta F+rW+G$，另有 $h(S)\ge H+T$。

## 三个不等式给出的上界

将贪心值归一化为一。若用全部最优动作与前 $a$ 步比较，则有

**(E3)**

```math
r h(O)\le M_{2+d} H,\qquad
M_\sigma=\max_{0\le\theta\le1}
\frac{\sigma-\beta I_\sigma(\theta)}{J_\sigma(\theta)},\qquad
I_\sigma(\theta)=\int_0^\theta(1-x/\sigma)^\alpha\,dx,\quad
J_\sigma(\theta)=I_\sigma(\theta)+(1-\theta)(1-\theta/\sigma)^\alpha .
```

具体地，对全部 $`a+b=\sigma a`$ 项作同样的记账价格估计，步分母为 $`\sigma a-t`$，两项损失上界分别为 $`\alpha f(O)`$ 和 $`\alpha H_t`$。用时间 $`-\log(1-x/\sigma)`$ 比较标量流 $`y'=V-y-\alpha\min(y,F_0)`$ 与离散递推。流的非负导数至少以速率一指数衰减。取 $`F_0=\min(f(O),H)`$，并选 $`\theta,\lambda`$ 使 $`F_0=\lambda I_\sigma(\theta)`$、$`H=\lambda J_\sigma(\theta)`$。当 $`V=\sigma\lambda`$ 时，流终点为 $`H`$。结合曲率便得到 (E3)。显示的商在 $`\sigma`$ 接近二时光滑依赖于 $`\sigma`$，且对 $`\theta`$ 一致，因此 $`M_{2+d}=M+O(d)`$。

在等容量构造中给额外名额配零值动作，可得 $R(1+d)\ge M$。为求一阶上界，只需考虑 $r h(O)\ge M-o(d)$ 且 $a^{-1}=o(d)$ 的有限实例。给定任一趋零的正比例差序列，都能选取有限实例逼近相应的极限系数，同时令目标误差和实际容量比例误差为 $o(d)$。由 (E3) 得 $H=1-O(d)$，再由 $T\ge qW+G$ 得 $T,G=O(d)$。当 $q>0$ 时，还有 $W=O(d)$。

选 $`\theta,\lambda`$ 使 $`\min\{F,H\}=\lambda I(\theta)`$、$`H=\lambda J(\theta)`$。略去 (E2) 第一式中的 $`L_t`$，应用等容量比较得 $`C\le2\lambda`$。令 $`c=C/\lambda-2`$、$`B=(W+G)/\lambda`$。由 $`r h(O)\le C-\beta F+rW+G`$ 及 $`r h(O)\ge M-o(d)`$，有 $`c=O(d)`$ 且 $`\theta\to\theta_*`$。等容量商的导数与 $`\alpha(1-\theta)(2-\beta I)/(2-\theta)-\beta J`$ 同号。后者的导数为 $`-\alpha(2-\beta I)/(2-\theta)^2\lt 0`$，在零处为正，在一处当 $`\beta\gt 0`$ 时为负、当 $`\beta=0`$ 时为零。这就证明了 $`\theta_*`$ 的唯一性。

在 $x=t/a$ 处，(E2) 给出 $H_t/\lambda$ 的步增量下界。将该增量除以网格长度 $1/a$ 后，所得下界为下列方程右侧的三项最大值

**(E4)**

```math
y'=\max\left\{
\frac{2+c-y-\alpha I(\theta)}{2-x},
\frac{2+c-(1+\alpha)y}{2-x},
\frac{2+c+B-(1+\alpha)y}{2+d-x}
\right\},
\qquad y(0)=0 .
```

第一项可以把 $F$ 截到 $H$，因为 $F>H$ 时，用 $\alpha H_t$ 得到的界已经推出截断后的第一项。第三项来自 $L_t\ge W+G-\ell b_{t+1}$。当 $a$ 足够大时，(E4) 的显式离散更新关于当前值不减，因为三项的斜率均有界。该流的解在 $[0,1]$ 上与显式迭代相差 $O(1/a)$，对这里使用的有界参数一致。事实上，在解的有界取值范围，向量场在 $x,y$ 中均为 Lipschitz，局部误差为 $O(a^{-2})$，逐步迭代 Lipschitz 界即得终点误差。因此 (E4) 的解满足 $y(1)\le J(\theta)+O(1/a)$。

在 $c=B=d=0$ 时，基准解 $y_0(x)$ 在 $[0,\theta]$ 上为 $I(x)$，之后为 $I(\theta)+(x-\theta)w(\theta)$。对每个 $\theta$ 定义

$$
K_\theta(x)=
\begin{cases}
(2-\theta)^\alpha/(2-x)^{2+\alpha}, &0\le x\le\theta,\\
(2-x)^{-2}, &\theta\le x\le1 .
\end{cases}
$$

当 $c,B=O(d)$ 时，下面的终点展开一致成立

**(E5)**

```math
y(1)-J(\theta)
=c\int_0^1 K_\theta(x)\,dx
+\int_0^\theta K_\theta(x)(B-dw(x))_+\,dx+O(d^2).
```

为证此式，记 $`v=y-y_0`$。向量场的扰动及其 Lipschitz 界给出 $`v=O(d)`$。零扰动时，第一、第二项的差值绝对值至少为固定正数乘 $`|x-\theta|`$，因为 $`w(x)\ge2^{-\alpha}`$。此时第三项与第二项重合。因此在 $`\theta`$ 附近一个长度为 $`O(d)`$ 的区间之外，$`x\lt \theta`$ 时最大值由第二、第三项决定，$`x\gt \theta`$ 时由第一项决定。前者给出 $`v'=[-(1+\alpha)v+c+(B-dw(x))_+]/(2-x)+O(d^2)`$，后者给出 $`v'=(-v+c)/(2-x)`$。在排除的区间内，三项只相差 $`O(d)`$，使用相应方程的误差也为 $`O(d)`$。求解这两个线性方程并将总误差 $`O(d^2)`$ 计入，即得 (E5)。

记 $`K=K_{\theta_*}`$、$`K_{\rm tot}=\int_0^1 K(x)\,dx`$。最优角的驻点条件是 $`\beta=M\alpha(1-\theta_*)/(2-\theta_*)`$，在 $`\beta=0`$、$`\theta_*=1`$ 时也成立。用 $`MJ(\theta_*)=2-\beta I(\theta_*)`$ 和 $`2-(1+\alpha)I(\theta_*)=(2-\theta_*)w(\theta_*)`$，积分得 $`K_{\rm tot}=1/M`$ 及 $`\int_0^{\theta_*}K/K_{\rm tot}=1-\beta/\alpha`$。在 (E5) 的一阶项中将 $`\theta`$ 换成 $`\theta_*`$，误差为 $`o(d)`$。由 $`T\ge qW+G`$、$`F\ge\lambda I(\theta)`$ 和 $`H+T\le1`$，得到

**(E6)**

```math
r h(O)-M\le
\lambda\left[D_0 B-\frac{1}{K_{\rm tot}}\int_0^{\theta_*}K(x)(B-dw(x))_+\,dx\right]+o(d).
```

具体地，由于剩余收益下界包含 $G$，在把 $G$ 的贡献并入 $D_0 B$ 前，它的系数为 $1-M$。

令 $`B=du`$，则 (E6) 中方括号内是 $`d`$ 乘以关于 $`u\ge0`$ 的凹函数。它的唯一最大点为 $`u_*=w(x_*)`$，其中

**(E7)**

```math
\frac{1}{K_{\rm tot}}\int_{x_*}^{\theta_*}K(x)\,dx=D_0,\qquad
0\lt x_*\lt \theta_* .
```

这是因为 $`0\lt D_0\lt 1-\beta/\alpha`$，其中严格上界等价于 $`q(M-\beta/\alpha)\gt 0`$。该函数在 $`u\le w(\theta_*)`$ 时递增，在 $`w(\theta_*)`$ 和 $`1`$ 之间导数严格递减，在 $`u\ge1`$ 时递减。其最大值为 $`\int_{x_*}^{\theta_*}Kw/K_{\rm tot}=\mathcal S`$，因为在该区间有 $`K(x)w(x)=w(\theta_*)/(2-x)^2`$。对 (E7) 作积分给出 $`(2-\theta_*)/(2-x_*)=z_*`$。由于 $`\lambda\to1/J(\theta_*)`$，(E6) 即得 (E1) 的上界斜率。

## 匹配构造

先固定充分小的 $`d\gt 0`$，再令 $`a\to\infty`$ 且 $`(b-a)/a\to d`$。从等容量构造中的 $`a`$ 对贪心和比较元素出发。贪心用标签 1。主要比较分配包含标签 2 上的 $`a`$ 个同元素动作及标签 1 上的 $`a`$ 个独立动作。增加 $`\ell=b-a`$ 个互异元素上的标签 2 比较动作，各给覆盖单点值 $`u_*`$。设共享覆盖给主要比较动作的前期步数比例趋于 $`\theta_d`$。当 $`\beta\gt 0`$ 时取 $`\theta_d=\theta_*`$，当 $`\beta=0`$ 时取 $`\theta_d=1-2d/\alpha`$。对充分小的 $`d`$，两种情况均有 $`\theta_d\gt x_*`$。令 $`p/a\to\theta_d`$，并从 $`P_1=1`$ 开始。在每步 $`i\le p`$ 选唯一非负的 $`\Delta_i`$ 满足

**(E8)**

```math
(2a-i)\Delta_i+\ell[\min(u_*,P_i)-\min(u_*,P_i-\Delta_i)]=\alpha P_i,
\qquad P_{i+1}=P_i-\Delta_i .
```

令当前贪心动作与仍可比较的 $2a-i$ 个主要比较动作各共享一块权为 $\Delta_i$ 的资源，与每个新增动作共享的资源权为它在上式中的价格下降量。主要比较动作的初始价格均为一。若某个动作的入流共享覆盖为 $v$，给它覆盖单点值 $v/\alpha$ 和 $g$ 单点值 $1-v/\alpha$。因为 $\Delta_i\le\alpha P_i/(2a-i)$ 且 $\sum_{i=1}^{a-1}(2a-i)^{-1}<1$，两项均非负。对这些 $g$ 单点值 $v_o$ 使用互补函数 $g(X)=(\sum_{o\in X}v_o-\beta\max_{o\in X}v_o)/r$，约定 $\max\varnothing=0$，其他动作的互补权为零。

第 $`p`$ 步之后，贪心价格保持为 $`P_{p+1}`$，只与新增动作共享资源，使每项新增动作的剩余覆盖降至 $`q u_*`$。当 $`a`$ 足够大时可以这样分配。冻结段的极限价格为 $`w(\theta_*)+O(d)`$，而 $`w(\theta_*)\ge2^{-\alpha}\gt q\ge q u_*`$。共需减少的量至多为 $`\ell P_{p+1}`$，可用量为 $`\alpha(a-p)P_{p+1}`$。当 $`\beta\gt 0`$ 时，冻结段比例在 $`d\downarrow0`$ 时仍为正。当 $`\beta=0`$ 时，每 $`a`$ 步的极限预算为 $`2dP_{p+1}`$，大于所需的 $`dP_{p+1}`$。用私有覆盖补足贪心单点值，并加入总量趋零的私有奖励，以严格选定早期贪心步骤。新增动作的当前价格始终不超过指定贪心价格。标签 1 满载后，贪心可以选完所有新增动作，其余动作没有可取得的收益。新增动作的共享份额为 $`\alpha`$，而主要比较动作中仍有两个相容的正互补权动作见证 $`\beta`$。

固定 $`d`$ 后取极限，在冻结前价格 $`P(x)`$ 满足 $`P'=-\alpha P/(2-x+d\,\mathbf 1_{\{P\lt u_*\}})`$，至 $`\theta_d`$ 后保持常量。这可在越过 $`u_*`$ 前后分别对 (E8) 作离散到连续比较得到。冻结前价格严格递减，穿越点附近的导数与零严格分离，故离散穿越步也收敛。令 $`Y(x)=\int_0^x P(t)\,dt`$、$`H=Y(1)`$，单位为每 $`a`$ 步。冻结前有恒等式

$$
2=(1+\alpha)Y(x)+(2-x)P(x)-d(u_*-P(x))_+
$$

这由求导并使用价格方程得到。令 $`F=Y(\theta_d)-d(u_*-P(\theta_d))_+/\alpha`$，即每 $`a`$ 步中主要比较动作的覆盖总值。冻结后有 $`2=Y(x)+(2-x)P(x)+\alpha F`$。在未缩放的单位下，这些恒等式使冻结前后的价格都恰达 (E4) 的最大项。冻结前，$`\alpha Y-d(u_*-P)_+`$ 递增至 $`\alpha F`$，所以第一项不超过所选价格。冻结后，$`\alpha(Y-F)\ge d(u_*-P)_+`$，其余两项均不超过该价格。

由于比较覆盖资源彼此不交，且最大 $`g`$ 权重项除以 $`a`$ 后趋零，比较值乘以 $`r`$ 后每 $`a`$ 步趋于 $`2-\beta F+r d u_*`$。贪心值趋于 $`H+q d u_*`$。用 $`F/H=I(\theta)/J(\theta)`$ 定义相应的角 $`\theta`$，再令 $`\lambda=H/J(\theta)`$。由价格方程的有界变化及 $`I/J`$ 在 $`\theta_*`$ 附近的导数严格为正，含 $`\theta_*=1`$ 的情形，可得 $`\theta=\theta_*+O(d)`$、$`\lambda=1+O(d)`$。$`2-\beta I-MJ`$ 在 $`\theta_*`$ 处的一阶导数为零，所以该基准项的变化为 $`O(d^2)`$。在本构造中，终点比较 (E5) 在误差 $`O(d^2)`$ 内取等，且末段收益恰为 $`q d u_*`$。故所得比较比值达到 (E1) 的上界斜率。实际最优值至少等于该比较值，这给出匹配的下界斜率并完成证明。
