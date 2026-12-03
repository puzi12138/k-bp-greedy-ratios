# 三标签等容量的四切割精确分支

[English](second-four-cut.md) · **简体中文**

三个标签各有 $`n\ge2`$ 个名额，每个元素至多取一个标签。目标 $`h=f+g`$ 归一且单调，贪心每步取最大可行边际。沿相容扩张，$`f`$ 的边际递减，$`g`$ 的边际递增。实际曲率取遍整个合法指派域。设

```math
0\le\beta\lt \alpha\lt 1,\qquad q=1-\alpha,\quad r=1-\beta,\quad \mu=1-\beta/\alpha.
```

记 $`\Gamma_{N,n}`$ 为 $`N`$ 个标签各有容量 $`n`$ 时，对指定实际曲率的所有有限实例及所有贪心平局规则，取贪心收益与正最优收益之比的下确界。令 $`R_N=r/\Gamma_{N,n}`$。

## 精确分支及适用区间

定义价格及其分段总价

**(1)**

```math
\begin{gathered}
w=1-\frac{\alpha}{2n-1},\qquad
U=qw,\qquad Z=U\left(1-\frac{\alpha}{n-1}\right),\\ H_0=1+(n-1)w,\qquad T=(n-\alpha)U,\qquad
R=\frac{2n-2\beta+(r/q)T}{H_0+T}.
\end{gathered}
```

四个切割的权重及中间坐标的余量如下。

**(2)**

```math
\begin{gathered}
v_D=r-qR,\qquad v_C=nqv_D,\\ v_A=\frac{R-1+\beta-\alpha\mu}{2n-1-\alpha},\qquad
v_B=\mu-v_A-v_C-v_D,\\ s_j=\frac{\beta}{\alpha}(2n-j)-R(n-j)
       +v_D[2n-j+\alpha(n-j)] (2\le j\lt n).
\end{gathered}
```

**定理。** 有 $`R_3\ge R`$，且

**(3)**

```math
R_3=R
\quad\Longleftrightarrow\quad
v_A,v_B,v_C,v_D\ge0\ \text{ and }\ s_j\ge0\quad(2\le j\lt n).
```

当 $`n=2`$ 时无须检查余量。当 $`n\ge3`$ 时，因 $`s_j`$ 对 $`j`$ 仿射，只需检查 $`s_2,s_{n-1}`$。固定 $`n,\alpha`$ 后，(3) 的全部判据都对 $`\beta`$ 仿射。判据成立时，每种平局规则均有 $`r/R`$ 的保证。保持容量与实际曲率的严格贪心实例可逼近此值。

在两档价格的曲率门槛以下仍有一个正长度的参数区间。令

**(4)**

```math
h_0=\frac{n-1}{2n-1},\qquad
h_1=\frac{n-2}{2n-2},\qquad
\alpha_-=\frac{n}{n+2-h_0},\qquad
\alpha_+=\frac{n}{n+1},\qquad
\beta_*=\frac{H_0-2nq}{H_0-2q}.
```

对每个 $`\alpha\in(\alpha_-,\alpha_+)`$，有 $`0\lt \beta_*\lt \alpha`$，且 (3) 在 $`\beta_*`$ 和紧邻其左侧的一个区间成立。在该左区间，三标签精确保证严格低于相同容量和曲率下的两标签保证。在 $`0\lt \alpha\lt \alpha_+`$ 内，等式区域的 $`\alpha`$ 轴投影恰为 $`[\alpha_-,\alpha_+)`$。在 $`\alpha_-`$ 处只有 $`\beta_*`$ 满足判据。两档价格达到最坏比要求 $`\alpha\ge\alpha_+`$。[已发表的两档判据第 4 节](../k-bp-three-two-level.zh-CN.md)

## 1. 固定价格切割与匹配构造

有限截止表中，步骤 $`j=1,\dots,2n`$ 各有一个比较列到期，第 $`n`$ 步另有 $`n`$ 个。第 $`j`$ 步的到期列数及累计到期列数分别为 $`a_j=1+n\mathbf 1_{\{j=n\}}`$ 和 $`M(j)=j+n\mathbf 1_{\{j\ge n\}}`$。比较动作在其截止步仍可竞争。每行只能向截止更晚的列提供共享覆盖。对非增价格 $`b_1=1,\ldots,b_{2n}\ge0`$，令 $`b_{2n+1}=0`$、$`u_j=b_j-b_{j+1}`$、$`H=\sum_j b_j`$、$`B_{\rm tot}=\sum_j a_j b_j`$。固定价格的有效比较值为

**(5)**

```math
V=B_{\rm tot}-\beta+\mu W,\qquad
W=\min_{1\le e\le 2n} C_e,\qquad
C_e=\alpha\sum_{h\lt e}b_h+
    \sum_{d\gt e}a_d\min\{b_e-b_d,\alpha b_d/q\}.
```

截止定理给出 $`R_3=\max_b V/H`$。任意贪心轨迹都可提取有效的截止表，可行表也能用严格贪心实例逼近实现。式 (5) 用各列给定截止价所确定的高度区间，选择最低部分并分配共享覆盖。[有限截止定理](../k-bp-fixed-n-directions/serial.zh-CN.md) · [固定价格消元](../k-bp-three-two-level.zh-CN.md)

切割 $`(e,k)`$ 对 $`e\lt d\le k`$ 使用最小值中的价格差项，对 $`d\gt k`$ 使用列预算项，给出线性上界 $`T_{e,k}\cdot u`$。记 $`z_+=\max(z,0)`$，则

**(6)**

```math
T_{e,k;j}=
\begin{cases}
\alpha j,\qquad j\lt e,\\ \alpha(e-1)+(M(k)-M(j))_++(\alpha/q)(M(j)-M(k))_+,\qquad j\ge e.
\end{cases}
\qquad
W=\min_{1\le e\le k\le2n}T_{e,k}\cdot u .
```

价格差项在 $`b_d\ge qb_e`$ 时取到最小值，允许阈值处两项同时取等。这说明 (6) 的等式成立。[有序切割公式](three-ordered-profiles.zh-CN.md)

考虑价格向量

**(7)**

```math
b^*=(1,\underbrace{w,\ldots,w}_{n-1},
             U,\underbrace{Z,\ldots,Z}_{n-1}).
```

有 $`q\lt w\lt 1`$ 和 $`U\gt Z\ge qU\gt 0`$。在 $`e=1`$ 处，早列对 (5) 的后项贡献 $`(2n-1)(1-w)=\alpha`$，晚列取列预算项。在 $`e=2`$ 处，首行已提供 $`\alpha`$，且第一个尾价 $`U=qw`$ 恰等于切换阈值。因此 $`C_1=C_2=\alpha+(\alpha/q)T`$，线性切割 $`A=(1,n)`$、$`B=(2,n)`$、$`C=(2,n+1)`$ 取等。对 $`3\le e\le n`$，切割多出 $`\alpha(e-2)w`$。

在 $`e=n+1`$ 处，后续价格均至少为 $`qU`$，故切割 $`D=(n+1,2n)`$ 取等。其值为 $`\alpha H_0+(n-1)(U-Z)=\alpha(H_0+U)=\alpha+(\alpha/q)T`$。在 $`e=n+2`$ 处仍为同一值，之后每个切割多出 $`\alpha(e-n-2)Z`$。由此 $`W=\alpha+(\alpha/q)T`$，将 $`B_{\rm tot}=2n-\alpha+T`$、$`H=H_0+T`$ 代入即得 $`V/H=R`$。

可直接实现上述价格。取互异元素 $`u_i,v_i,\xi_i`$，$`1\le i\le n`$，让贪心先取 $`(u_i,1)`$，再取 $`(v_i,2)`$。比较动作依次为 $`(u_i,2)`$、$`(\xi_i,1)`$ 和 $`(v_i,3)`$。第一组分别在第 $`1,\dots,n`$ 步到期，第二组统一在第 $`n`$ 步到期，第三组分别在第 $`n+1,\dots,2n`$ 步到期。三组组成一个用满这三个标签容量的可行比较指派。

首个早列的覆盖单点值为零，互补单点值为一。其余 $`2n-1`$ 个早列的覆盖单点值为 $`(1-w)/\alpha`$，互补单点值为 $`1-(1-w)/\alpha`$。首行向这些列各提供 $`1-w`$ 的共享覆盖，恰用完预算 $`\alpha`$，使所有仍可行的早列报价降为 $`w`$。第一个晚列只有覆盖单点值 $`U/q=w`$，其余晚列只有覆盖单点值 $`Z/q`$。至第 $`n`$ 步结束，由第 $`2,\dots,n`$ 行支付各晚列单点值与 $`U`$ 之差。差额均非负，总和 $`T/q-nU=(n-1)\alpha w`$ 恰为这些行的共享预算。第一个尾行再给余下晚列各支付 $`U-Z`$，恰用去 $`\alpha U`$，把余下的尾段报价降至 $`Z`$。每个晚列在截止前共收到其覆盖单点值的 $`\alpha`$ 倍。

每笔共享量实现为对应两个动作间的独立覆盖资源，再用私有资源补足单点。每个动作的共享比例至多为 $`\alpha`$，首个贪心动作覆盖相容比较动作 $`(u_2,2)`$ 单点值的 $`\alpha`$ 倍，故实际次模曲率为 $`\alpha`$。互补函数定义为 $`g(X)=(\sum_{o\in X}y_o-\beta\max_{o\in X}y_o)/r`$，其余动作的 $`y`$ 权为零，空集最大值取零。每个动作的边际介于其单点权与单点权除以 $`r`$ 之间。在 $`(u_1,2)`$ 后加入 $`(\xi_1,1)`$ 取到上界，故实际超模曲率为 $`\beta`$。

给指定贪心动作按顺序加入严格递减的私有正奖励，最后一个标签上的新元素补位动作也纳入此顺序。以上报价保证每步选择唯一。令奖励趋零，贪心收益趋于 $`H_0+T`$。比较指派的覆盖值为 $`1+T/q`$，互补总权为 $`2n-1`$，最大互补权为一。其有效收益为 $`2n-2\beta+(r/q)T`$，故 $`R_3\ge R`$。在判据成立的区域，普遍下界进一步给出对真实最优值的比值极限。

## 2. 四切割判据的证明

用 (2) 的 $`v_A,v_B,v_C,v_D`$，其和为 $`\mu`$。当它们非负时，(6) 对任一价格向量给出

**(8)**

```math
RH-V\ge \sum_{j=1}^{2n}\widehat s_j u_j,\qquad
\widehat s_j=Rj-M(j)+\beta-\sum_{i\in\{A,B,C,D\}}v_i T_{i;j}.
```

坐标 $`1`$ 上，四个切割的系数分别为 $`2n-1,\alpha,\alpha,\alpha`$，由 $`\widehat s_1=0`$ 得到 $`v_A`$。在 $`j=n+1,\dots,2n`$ 上，前三割斜率为 $`\alpha/q`$，第四割斜率为 $`-1`$。由余量的斜率为零得到 $`v_D=r-qR`$。从 $`j=n`$ 到 $`j=n+1`$ 四个切割分别增加 $`\alpha/q,\alpha/q,-1,n-1`$，由两处余量相等得到 $`v_C=nqv_D`$。价格表 (7) 在四个切割上均取等，且 $`V=RH`$。其正价格差位于 $`1,n,n+1,2n`$，故 (8) 在 (7) 处的等式迫使 $`\widehat s_n=\cdots=\widehat s_{2n}=0`$。

对 $`2\le j\lt n`$，从该坐标的余量中减去坐标 $`n`$ 的余量。前三割的系数差均为 $`2n-j`$，第四割的系数差为 $`-\alpha(n-j)`$。由此 $`\widehat s_j=s_j`$，得到 (3) 的充分性。

必要性用到全局对偶证书。以 $`ju_j/H`$ 为概率的向量取遍全部概率分布，所以最大化 $`V/H`$ 等价于有限零和博弈，收益矩阵为 $`[M(j)-\beta+\mu T_{e,k;j}]/j`$。极小方最优混合策略乘 $`\mu`$，便给出由全部线性切割支持的 (8) 型证书，且各处余量非负。对每个最大化价格向量，正权只能分配给该向量的紧切割，正价格差只能出现在零余量坐标。

若 $`n\ge3`$，在 (7) 中把 $`b_{n+2}`$ 提高 $`\varepsilon`$，把 $`b_{2n}`$ 降低 $`\varepsilon`$。当 $`\varepsilon\gt 0`$ 足够小时，改动后的价格严格在 $`qU,U`$ 之间，且两者总和保持。$`H,B_{\rm tot}`$ 及起始步为 $`1,2,n+1`$ 的切割值保持不变。起始步为 $`n+2`$ 的切割增加 $`(n-1)\varepsilon`$，原先严格的切割由连续性仍为严格。取等的线性割恰为 $`A,B,C,D`$，坐标 $`1,n,n+1,2n`$ 仍有正价格差。若 $`R_3=R`$，四个切割上的证书须在这些坐标取零余量，上述方程唯一确定 (2) 的权重，其余早段余量也须非负。

若 $`n=2`$，价格表 (7) 的两个额外紧切割是 $`E=(3,3)`$ 与 $`F=(4,4)`$，其全坐标向量满足

**(9)**

```math
T_E=qT_B+\alpha T_C,\qquad T_F=\alpha T_D+qT_E .
```

所以可把这两个切割的权重重新分配给选定的四个切割，并保留各处余量。四个价格差都为正，同一组方程仍唯一确定 (2)。这证明了必要性，且判据失败时有 $`R_3\gt R`$。

## 3. 两档门槛以下的正长度区间

设早段单独的系数为 $`P(\beta)=(2n-2\beta)/H_0`$。解 $`P(\beta)=r/q`$ 得 $`\beta_*`$，且

**(10)**

```math
\frac{\beta_*}{P(\beta_*)}=\frac{H_0-2nq}{2(n-1)},\qquad
\alpha h_1\lt \frac{\beta_*}{P(\beta_*)}\lt \alpha h_0
\quad\Longleftrightarrow\quad
\alpha_-\lt \alpha\lt \alpha_+ .
```

由 $`H_0=n-\alpha h_0`$，(10) 两侧的不等式分别化为 $`\alpha(n+2-h_0)\gt n`$ 与 $`\alpha(n+1)\lt n`$。在所述范围内，$`H_0-2nq\gt 0`$ 且 $`H_0\lt 2n-2\alpha`$，所以 $`0\lt \beta_*\lt \alpha`$。又 $`h_0\lt 1`$，故 $`\alpha`$ 区间非空。

在 $`\beta_*`$ 处，$`R=P(\beta_*)=r/q`$ 使 $`v_D=v_C=0`$，而 $`v_B=Rh_0-\beta_*/\alpha\gt 0`$、$`v_A=\alpha(R-\mu)/(2n-1-\alpha)\gt 0`$。由 (10) 及 $`(n-j)/(2n-j)\le h_1`$，全部中间余量严格为正。因 $`1/q\gt 2/H_0`$，从左侧趋近 $`\beta_*`$ 时有 $`r/q\gt P(\beta)`$。(1) 的 $`R`$ 是两者的正权平均，所以 $`v_D,v_C`$ 都变为正，其他严格不等式由连续性保持。

两标签有限表恰为上述早段的行与列。价格 $`(1,w,\ldots,w)`$ 用同一首行共享构造达到 $`P(\beta)`$。两标签的切割 $`(1,n),(2,n)`$ 分别取权 $`\mu-\widetilde v_B,\widetilde v_B`$，其中 $`\widetilde v_B=P(\beta)h_0-\beta/\alpha`$。坐标 $`1,n`$ 的余量均为零，中间余量为 $`(\beta/\alpha)(2n-j)-P(\beta)(n-j)`$。在 $`\beta_*`$，两权和所有中间余量严格为正，并在其左邻域保留。故该邻域内 $`R_2=P(\beta)`$。在 $`\beta_*`$ 左侧的一段正长度区间内，$`R_3=R\gt P(\beta)=R_2`$，从而三标签比值严格下降。[两标签有限截止公式](../k-bp-finite-equal.zh-CN.md)

为确定投影左端，先由 $`v_D\ge0`$ 得 $`\beta\le\beta_*`$。当 $`n=2`$ 时，$`\alpha\lt \alpha_-`$ 即有 $`\beta_*\lt 0`$，故无法取等。对 $`n\ge3`$，记 $`c_R=-\partial_\beta R=(2+T/q)/(H_0+T)`$、$`c_D=-\partial_\beta v_D=(H_0-2q)/(H_0+T)`$。有 $`0\lt c_D\lt 1`$，下列第一式给出 $`c_R\gt \alpha`$。

**(10a)**

```math
\begin{gathered}
(H_0+T)(c_R-\alpha)=2-\alpha+wq(nq+\alpha^2)\gt 0,\\ \partial_\beta s_2=(2n-2)(1/\alpha-c_D)+(n-2)(c_R-\alpha c_D)\gt 0 .
\end{gathered}
```

若 $`\alpha\lt \alpha_-`$ 且 $`\beta_*\ge0`$，由 (10) 得 $`s_2(\beta_*)\lt 0`$，故所有 $`\beta\le\beta_*`$ 均失败。在 $`\alpha=\alpha_-`$、$`\beta=\beta_*`$ 处，两项早割权为正，两项尾相关割权为零。对 $`n\ge3`$，(10) 给出 $`s_2=0`$ 且其余中间余量非负，$`s_2`$ 的严格递增性排除更小的 $`\beta`$。对 $`n=2`$，则由 $`\beta_*=0`$ 直接得到唯一性。

例如 $`n=3,\alpha=7/10`$ 时，(3) 给出的完整区间与系数为

**(11)**

```math
\frac{12789}{45317}\le\beta\le\frac{23}{53},
\qquad
R_3=\frac{39890-19890\beta}{16567}.
```

左端由 $`s_2=0`$ 决定，右端的 $`v_D=v_C=0`$。[有序切割通用枚举](three-ordered-profiles.zh-CN.md)
