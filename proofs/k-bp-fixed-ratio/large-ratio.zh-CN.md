# 两标签在容量充分不等时的精确公式

[完整结论](fixed-ratio.zh-CN.md) · [English](large-ratio.md) · [单标签尾段的精确条件值](conditional-tail.zh-CN.md) · [大容量比公式的显式阈值](threshold.zh-CN.md) · [曲率 $`(\alpha,\beta)=(0.9,0.2)`$ 的显式阈值](large-certificate.zh-CN.md)

一个动作把一个元素赋给一个标签。合法分配至多对每个元素取一个动作。总目标为 $`h=f+g`$，两分量归一、非负且单调。在相容扩张下，$`f`$ 的边际递减，$`g`$ 的边际递增。两项曲率按所有合法分配计算。贪心每步选取仍满足分标签容量且边际最大的动作，直到无法继续。

固定次模与超模部分的实际曲率 $`0\le\beta\lt \alpha\lt 1`$。记 $`q=1-\alpha`$、$`r=1-\beta`$ 和 $`c_\alpha=(1-e^{-\alpha})/\alpha`$。考虑 $`r/q\gt M`$ 的正收益尾段区域，其中

```math
w(\theta)=(1-\theta/2)^\alpha,\qquad
I(\theta)=\int_0^\theta w(x)\,dx,\qquad
Q(\theta)=(1-\theta)w(\theta),\qquad
J(\theta)=I(\theta)+Q(\theta),\qquad
M=\max_{0\le\theta\le1}\frac{2-\beta I(\theta)}{J(\theta)}.
```

对时间区间长度 $t\ge0$，定义

```math
\Phi_t(W,L,G)=\int_0^t\max\{qW+G,(W-L+G)e^{-\alpha x}\}\,dx.
```

记 $\Gamma_{\le K}$ 为两项容量是正整数、容量比至多为 $K$ 的所有有限实例上的最坏贪心近似比。容量比指较大容量除以较小容量。记 $\gamma(1,K)$ 为较小容量趋于无穷、容量比趋于 $K$ 时，容量向量各自的最坏比的极限。固定比例定理保证这个极限存在，可以用容量对 $(n,\lfloor Kn\rfloor)$ 求取。

**定理。** 存在只依赖曲率的有限阈值 $K_0=K_0(\alpha,\beta)>1$，使每个实数 $K\ge K_0$ 都满足

**(1)**

```math
\Gamma_{\le K}=\gamma(1,K)=\frac r{R_K},\qquad
R_K=\max_{\substack{0\le\theta\le1\\ z\ge0}}
\frac{2-\beta I(\theta)+rz}
{J(\theta)+\Phi_{K/(K-1)}(z,\alpha Q(\theta),0)} .
```

下界对容量比至多为 $K$ 的每组有限容量和每种贪心平局规则均成立。匹配构造使用容量 $(n,\lfloor Kn\rfloor)$，在固定 $K$ 下令 $n\to\infty$ 逼近精确值。构造实现指定的实际曲率，每种平局处理都取得同一贪心值。

## 使用比较动作总数改进前段估计

补入零值元素，使贪心填满两项容量。设首个标签在第 $`m`$ 步满载，之后贪心还有 $`d`$ 步。记 $`s_i`$ 为第 $`i`$ 步的贪心动作，$`S_t=\{s_1,\ldots,s_t\}`$ 为前缀，$`a_i`$ 为第 $`i`$ 步的收益，$`H=\sum_{i=1}^m a_i`$，$`T`$ 为后续贪心收益。选一个正值的最优解 $`O`$。以 $`D`$ 收集 $`O`$ 中使用第二标签且在第 $`m`$ 步后元素仍未被分配的动作，至多取 $`d`$ 个。令 $`\ell=|D|`$、$`P=O\setminus D`$，并记

```math
W=f(D),\quad L_t=W-f(D\mid S_t),\quad L=L_m,\quad
F=f(P\mid D),\quad G_P=\sum_{o\in P}g(\{o\}),\quad G_D=\sum_{o\in D}g(\{o\}),\quad
C=F+G_P .
```

所有条件值都在相容分配上计算。两标签证明的条件化交换估计对 $0\le t<m$ 给出

**(2)**

```math
qF\le X_t,\qquad F\le X_t+\alpha f(S_t)-L_t,\qquad
0\le L_{t+1}-L_t\le\alpha\,\Delta_{s_{t+1}}f(S_t),
```

其中 $X_t$ 汇总 $P$ 中各动作的 $f$ 边际。若元素尚未分配，就在 $S_t$ 上记边际。其余动作在贪心分配同一元素前记边际。同一估计还给出 $L\le\alpha W$。

为改进前段界，令 $`b_i=\min_{1\le j\le i}a_j`$、$`H^b_t=\sum_{i=1}^t b_i`$ 和 $`H^b=H^b_m`$。未来会选中的动作在此前每个贪心前缀均可行。由 $`f`$ 边际递减，该动作被选中时的 $`f`$ 边际至多为 $`b_i`$。故 $`f(S_t)\le H^b_t`$，且 $`H^b_t-L_t/\alpha`$ 非负且单调不减。每个比较动作在前段仍可行时，$`f`$ 边际加上 $`g`$ 单点值也单调不增，在此前每个可行步骤都至多等于该步的实际贪心收益。故在第 $`i`$ 步记下的该值至多为 $`b_i`$，在 $`S_t`$ 上记下的值至多为 $`b_{t+1}`$。

在第 $`m`$ 步后，$`P`$ 中元素尚未分配的动作至多有 $`m`$ 个。其中使用首个标签的动作数至多为它的容量。由 $`D`$ 的选择，使用第二标签的这类动作至多有 $`m`$ 减去首标签容量个。又有 $`|O|\le m+d`$，所以 $`|P|\le \min\{2m,m+d-\ell\}`$。令 $`p=(m-d+\ell)_+`$ 及 $`\delta=p/m`$。若前 $`t`$ 个贪心步骤中有 $`j_t`$ 步分配了 $`P`$ 中比较动作的元素，则 $`X_t+G_P`$ 至多为这 $`j_t`$ 步的 $`b_i`$ 之和再加 $`(|P|-j_t)b_{t+1}`$。其余 $`t-j_t`$ 步各有 $`b_i\ge b_{t+1}`$。结合 (2) 可得

**(3)**

```math
C\le H^b_t+(2m-p-t)b_{t+1}+\alpha\min\{H^b_t,k_b\},
\qquad k_b=\min\{F,H^b-L/\alpha\}.
```

这是因为 (2) 分别以 $\alpha F$ 和 $\alpha(H^b_t-L_t/\alpha)$ 控制 $F-X_t$。后一项单调增加到 $\alpha(H^b-L/\alpha)$，且至多为 $\alpha H^b_t$。

用 $`k_b/H^b=I(\theta_b)/J(\theta_b)`$ 选取 $`\theta_b`$，记 $`\lambda_b=H^b/J(\theta_b)`$。第一步各单点都可行，而 $`r\gt 0`$ 且最优值为正保证至少一个正单点值，故第一步收益为正且 $`H^b\gt 0`$。$`I/J`$ 从零连续递增到一，因而 $`\theta_b`$ 定义良好。下文简写 $`I_b=I(\theta_b)`$、$`Q_b=Q(\theta_b)`$ 和 $`J_b=J(\theta_b)`$。式 (3) 的标量比较使用流 $`y'=C-y-\alpha\min\{y,k_b\}`$ 及初值 $`y(0)=0`$。对分母 $`u\ge2`$，时长 $`-\log(1-1/u)`$ 内的流增量至多为起始导数除以 $`u`$，因为沿流的导数至少以速率一指数衰减。相应离散更新的斜率至少为 $`1-(1+\alpha)/u\gt 0`$，所以单调递增。逐步比较后，$`H^b`$ 至少为累计时长上的流终值。

在 (3) 取 $p=0$ 仍保留不等式，累计时长为 $\log 2$。当 $C=2\lambda_b$，流在 $\log 2$ 达到 $H^b$，此时导数为 $\lambda_b w(\theta_b)$。换到 $x=2(1-e^{-s})$，流先沿 $\lambda_b I(x)$ 增长至 $x=\theta_b$，之后关于 $x$ 的斜率恒为 $\lambda_b w(\theta_b)$。在 $\log 2$ 后，因 $H^b\ge k_b$，方程右侧关于 $y$ 的斜率恒为 $-1$。对于 $C'\ge C$ 的两个流，其差值 $e(s)\ge0$ 满足 $(C'-C)-(1+\alpha)e\le e'\le(C'-C)-e$，所以每个正时长的流终值关于 $C$ 严格递增，Lipschitz 常数至多为一。使用时长 $\log 2$ 可得 $C\le2\lambda_b$。

当 $p<m$ 时，保留 (3) 的真实分母，累计时长恰为 $\log((2m-p)/(m-p))$。若 $C=2\lambda_b$，额外时长使流超过 $H^b$ 达 $\lambda_b w(\theta_b)\delta/(2-\delta)$。由 $w\ge2^{-\alpha}$ 和 $J\le1$，超出部分至少为 $2^{-\alpha}H^b\delta/(2-\delta)$。用流的 Lipschitz 界得到

**(4)**

$$
C\le 2\lambda_b-c_bH^b,\qquad
c_b=2^{-\alpha}\frac{\delta}{2-\delta}.
$$

因此前段比较系数的损失至少为 $\delta H^b$ 的一个正常数倍。

## 大容量比下的普适下界

记 $`R_*`$ 为不限制容量时的精确系数，即 (1) 中尾段时长取一的最大值。其唯一最大参数是 $`(\theta_*,z_*)`$，满足 $`z_*\gt Q(\theta_*)\gt 0`$，且 $`s_*=(z_*-\alpha Q(\theta_*))/z_*\in(q,qe^\alpha)`$。若一列实例的贪心比趋于 $`r/R_*`$，则两标签近紧性定理在原规范化 $`\lambda=H/J(\theta)`$ 下给出

**(5)**

```math
\frac{H}{H+T}\ \longrightarrow\ \frac{J(\theta_*)}{J(\theta_*)+\Phi_1(z_*,\alpha Q(\theta_*),0)}\gt 0,\qquad
\liminf\frac{d-\ell}{m}\ge1,\qquad
\frac{W-L+G_D}{H}=O(1).
```

固定比例证明第 7.1 节还给出对每个这样的序列，充分靠后的实例均有 $\ell>0$，并满足完整尾段时长下界

**(6)**

$$
T\ge \Phi_{d/\ell}(W,L,G_D).
$$

这条引理的初始系数为 $`A_0=W-L+G_D`$ 与 $`B_0=qW+G_D`$。完整时长 $`t=u/v`$ 中，$`u`$ 为剩余步骤数，$`v`$ 为 $`D`$ 中剩余可行动作数。证明在 $`u\gt v`$ 时先将时长截为一。由近紧性，此段未选中 $`D`$ 内动作的步骤总收益很小，因此指数支在靠近零的固定区间内占优。由此加强的势差估计也使此段选中 $`D`$ 内动作的总收益很小，故此段一致满足 $`t=1+o(1)`$。加强的势差估计仍覆盖完整时长下选中 $`D`$ 内动作的步骤，未选中时则使用原势差估计。此处只沿着趋近不限制容量时的最坏比的序列应用该引理。

在这些序列上，新的规范化与原规范化渐近一致。事实上 $`C\le2\lambda_b`$、$`F\ge\lambda_b I_b`$、$`L\le\alpha\lambda_b Q_b`$。结合普通尾段界 $`T\ge\Phi_1(W,L,G_D)`$ 和 $`R_*c_\alpha\gt 1`$，与原变分式作相同的比较便得 $`rh(O)\le R_*(H^b+T)`$。因此由 (5) 有 $`0\le H-H^b\le (H+T)-rh(O)/R_*=o(H)`$。原切换值 $`\min\{F,H-L/\alpha\}`$ 与 $`k_b`$ 的差至多为 $`H-H^b`$。由 $`I/J`$ 连续严格递增且反函数连续，得 $`\theta_b-\theta\to0`$ 与 $`\lambda_b/\lambda\to1`$。特别地，由 (5) 有 $`A_0=O(H^b)`$ 和 $`\delta\to0`$。

对 $`K\gt 1`$，令 $`t_K=K/(K-1)`$。式 (1) 的分式至多为无容量约束的分式，后者随 $`z\to\infty`$ 一致趋于 $`r/c_\alpha\lt 2`$。取 $`z=0`$ 可得到 $`M\gt 2`$，所以最大值存在，且所有最大点的 $`z`$ 都在公共有界区间内。此外，$`R_K\le R_*`$，而代入 $`(\theta_*,z_*)`$ 可得 $`R_K\to R_*`$。

反设存在任意大的实数 $K$，使某个有限实例违反 $rh(O)\le R_K(H+T)$。取一列这样的 $K\to\infty$ 及相应实例。由于 $R_K\to R_*$，且所有实例满足不限制容量时的下界，这些实例趋近原最坏比。因此 (4) 及 (6) 终将成立，其中 $\delta\to0$ 保证 $p<m$。

容量比至多为 $K$ 时有 $d\le Km$。由 $\delta$ 的定义，有 $d-\ell\ge(1-\delta)m$，故

**(7)**

$$
\frac d\ell\ge\frac{K}{K-1+\delta},
\qquad
\left(t_K-\frac d\ell\right)_+
\le\frac{K\delta}{(K-1)(K-1+\delta)}\le \frac{4\delta}{K}\qquad(K\ge2).
$$

因为 $A_0\ge B_0\ge0$，初始系数 $A_0$ 控制 $\Phi_t(W,L,G_D)$ 在所有非负时间的被积函数。由 (6) 和 (7) 得 $\Phi_{t_K}(W,L,G_D)\le T+4A_0\delta/K$。令 $z_b=W/\lambda_b$。由于 $L\le\alpha\lambda_b Q_b$，而两支同时加入 $G_D$ 后逐点最大值至少增加 $G_De^{-\alpha x}$，得到

**(8)**

$$
\lambda_b\bigl[J_b+\Phi_{t_K}(z_b,\alpha Q_b,0)\bigr]+c_\alpha G_D
\le H^b+\Phi_{t_K}(W,L,G_D).
$$

由 (4)、$`F\ge\lambda_b I_b`$ 和 $`r g(O)\le G_P+G_D`$ 得

**(9)**

$$
\begin{aligned}
rh(O)
&\le \lambda_b(2-\beta I_b+rz_b)+G_D-c_b H^b\\
&\le R_K\bigl[H^b+\Phi_{t_K}(W,L,G_D)\bigr]-c_bH^b\\
&\le R_K(H+T)+4R_K A_0\delta/K-c_bH^b .
\end{aligned}
$$

第二行使用 (8)、(1) 以及 $`R_K\ge M\gt 2`$ 所保证的 $`R_Kc_\alpha\gt 1`$。沿反例序列，$`R_K\le R_*`$ 且 $`A_0=O(H^b)`$。又有 $`c_b\ge 2^{-\alpha-1}\delta`$，故充分大的 $`K`$ 下，(9) 的最后两项之和非正。$`\delta=0`$ 时两项都为零。这与反例的选取矛盾，故存在只由曲率决定的有限阈值。阈值以上，每个有限实例均满足下界。

## 匹配构造

由最大点的公共紧区间及尾段时长为一时最大点的唯一性，(1) 的每组最大参数 $`(\theta_K,z_K)`$ 都随 $`K\to\infty`$ 趋于 $`(\theta_*,z_*)`$。所以充分大的 $`K`$ 满足 $`z_K\gt Q(\theta_K)\gt 0`$ 及 $`z_K/(K-1)\lt w(\theta_K)`$。固定这样的 $`K`$。使用两标签证明的正收益尾段构造，取 $`n`$ 个主要贪心元素、$`2n`$ 个主要比较动作、$`\ell=\lfloor Kn\rfloor-n`$ 个尾段比较元素，以及 $`d=\lfloor Kn\rfloor`$ 个尾段贪心竞争动作。标签 1 的容量为 $`n`$，标签 2 的容量为 $`d`$。比较分配在标签 2 上使用 $`n`$ 个主要比较动作及全部 $`\ell`$ 个尾段比较动作，因而满足两项容量。取 $`1\le p_n\lt n`$ 使 $`p_n/n\to\theta_K`$，记前段冻结价格为 $`l_n`$，并置 $`Q_n=(n-p_n)l_n/n`$、$`z_n=\max\{z_K,Q_n\}`$ 和 $`B_n=nz_n/\ell`$。前段结束时每个尾段比较动作的边际为 $`y_0=B_n-\alpha nQ_n/\ell`$，尾段的递推为

```math
y_{j+1}=\max\{qB_n,(1-\alpha/\ell)y_j\},\qquad 0\le j\lt d.
```

给第 $`j+1`$ 个竞争动作单点值 $`y_j+\eta_n`$，其中 $`\eta_n=\min\{d^{-2},(B_n-y_0)/2\}\gt 0`$。它与每个尾段比较动作共享 $`y_j-y_{j+1}`$ 的权重。每个竞争动作和尾段比较动作损失的共享比例至多为 $`\alpha`$。与原构造相同，主要比较动作见证两项实际曲率。新动作的单点值以 $`B_n`$ 为上界，且 $`B_n\to z_K/(K-1)\lt w(\theta_K)`$，而前段最低价格趋于 $`w(\theta_K)`$。因此充分大的 $`n`$ 下，尾段动作不会干扰前段贪心。尾段奖励使贪心竞争动作严格超过当时的比较动作。规定的尾段竞争动作只有在到达地板时才可能平局，平局动作收益相同，共享权重均为零。

比较分配值乘以 $r/n$ 后趋于 $2-\beta I(\theta_K)+rz_K$，前段贪心收益除以 $n$ 后趋于 $J(\theta_K)$。在固定 $K$ 下，由 $d/\ell\to t_K$，尾段收益除以 $n$ 后经黎曼求和趋于 $\Phi_{t_K}(z_K,\alpha Q(\theta_K),0)$。归一化后的奖励趋于零。实际最优值至少为构造的比较值，故沿这些容量对的渐近最坏比至多为 $r/R_K$。结合所有有限实例的下界及 $\Gamma_{\le K}\le\gamma(1,K)$，得到 (1) 的两个等式。

## 标量方程

在充分大的 $K$ 下，也可将 (1) 的分母写为

$$
J(\theta)+\Phi_1(z,\alpha Q(\theta),0)+\frac{qz}{K-1}.
$$

该分母至多为 (1) 的分母。替换所得分式仍以不限制容量时的分式为上界，其最大点也趋于 $`(\theta_*,z_*)`$。因为 $`s_*\lt qe^\alpha`$，充分大的 $`K`$ 下，每个此类最大点的常数支都已在 $`x=1`$ 时占优。两个分母就在这些最大点相等，因而可以替换。

原标量消元仍成立，只需把试探量 $`r/R`$ 改为 $`r/R-q/(K-1)`$。对靠近 $`R_*`$ 的试探值 $`R`$ 以及充分大的 $`K`$，该量属于 $`(q,c_\alpha)`$。当 $`Q\gt 0`$ 时，关于 $`z`$ 的尾段净收益在 $`z=\alpha Q/(1-s)`$ 处达到最大，其中 $`s\in(q,qe^\alpha)`$ 满足下列第一个方程。最大值为 $`R(1-q/s)Q`$。令 $`s=1-\alpha Q/z`$ 后对尾积分求导即可得到这些式子。在 $`0\le z\le Q`$ 上尾段净收益递增，$`Q=0`$ 时最大值为零。因此下式确定 $`R_*`$ 附近的 $`R_K`$：

**(10)**

```math
q+\frac{1-q/s-q\log(s/q)}{\alpha}=\frac rR-\frac q{K-1},
\qquad
\max_{0\le\theta\le1}
\left\{2-(\beta+R)I(\theta)-\frac{Rq}{s}\,Q(\theta)\right\}=0 .
```

第一个等式的左端在指定区间内随 $s$ 严格递增。末次角度优化后的余量是分子减去 $R$ 倍正分母后所得的最大值，故随 $R$ 严格递减。由此根唯一，角度优化与不限制容量时相同。
