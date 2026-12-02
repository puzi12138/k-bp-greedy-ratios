# 分割标签容量得到的有限贪心锐界

[English](partition-curvature.md) · **简体中文**

每个元素至多取一个标签。$`N\ge2`$ 个标签分别有预定的正整数容量 $`C=(C_1,\ldots,C_N)`$。贪心从空指派开始，每步选择当前边际收益最大的可行动作，直到无可行扩张。目标 $`h=f+g`$ 是两个归一化单调函数之和。在相容扩张下，$`f`$ 的边际不增，$`g`$ 的边际不减。实际曲率 $`\alpha,\beta`$ 在满足每个元素至多取一个标签的全指派域上度量。令 $`\Gamma(C;\alpha,\beta)`$ 为在给定容量和实际曲率下，遍历有限实例及平局选择时，贪心值与正最优值之比的下确界。

记 $`P=\sum_{i=1}^N C_i`$、$`C(I)=\sum_{i\in I}C_i`$、$`q=1-\alpha`$ 和 $`r=1-\beta`$。定义

```math
K=\max_{I\subseteq[N]}\min\{C(I),P-C(I)\}
 =\max\{C(I): I\subseteq[N],\ C(I)\le P/2\}.
\tag{1}
```

**定理。** 对每个上述 $`C`$ 和 $`0\le\alpha\le\beta\lt 1`$，有

```math
\Gamma(C;\alpha,\beta)=\frac{r}{2-\beta/K}.
\tag{2}
```

下界对任意平局规则成立，保持预定容量和实际曲率的有限严格贪心实例可逼近它。两标签时 $`K=\min(C_1,C_2)`$，即恢复已有精确式。[两标签定理，第 2.2 节](../k-bp-capacity-proportions.zh-CN.md)

## 下界

任取贪心输出 $`S`$，记各步收益为 $`a_i`$，并取 $`h(O)\gt 0`$ 的最优指派 $`O`$。对 $`o\in O`$，记 $`f_o=f(\{o\})`$、$`g_o=g(\{o\})`$ 和 $`v_o=r f_o+g_o`$，再定义

```math
H=h(S)=\sum_i a_i,\quad U=\sum_{o\in O}v_o,\quad
L=\max_{o\in O}v_o,\quad G=\max_{o\in O}g_o,\quad D=2H-U .
\tag{3}
```

当 $`o`$ 仍可加入当前前缀时，其边际至少为 $`q f_o+g_o\ge v_o`$，因为 $`q\ge r`$。

对 $`t\gt 0`$，记 $`M(t)=\#\{o\in O:v_o\ge t\}`$ 和 $`J(t)=\#\{i:a_i\ge t\}`$。取首个收益低于 $`t`$ 的步骤之前的前缀。若每步收益均不低于 $`t`$，取整个轨迹。设前缀长度为 $`m`$，其中已满标签的容量和为 $`s`$，则 $`s\le m\le J(t)`$。每个计入 $`M(t)`$ 的动作都被已占元素或已满标签挡住。否则其边际会使下一步收益至少为 $`t`$，或在轨迹终点仍有可行扩张。由于 $`O`$ 中每个元素至多使用一次，已占元素最多挡住 $`m`$ 项。已满标签最多再挡住 $`O`$ 中的 $`s`$ 项。因此

```math
\begin{gathered}
M(t)\le\min\{P,m+s\},\qquad
M(t)\le 2J(t),\\
M(t)-J(t)\le \min\{P-m,s\}\le\min\{P-s,s\}\le K.
\end{gathered}
\tag{4}
```

这种前缀取法允许后续收益回升到 $`t`$ 以上。(4) 的最后一步对该前缀中的已满标签子集应用 (1)。

有 $`H=\int_0^\infty J(t)\,dt`$、$`U=\int_0^\infty M(t)\,dt`$，且 $`t\gt L`$ 时 $`M(t)=0`$。将 $`M(t)\le J(t)+K`$ 积分到 $`L`$，得到 $`D\ge H-KL`$。每个最优动作在空指派时都可行，其单点值至少为 $`v_o`$，所以 $`a_1\ge L`$。在 $`(L,a_1]`$ 上，$`2J(t)-M(t)\ge2`$，而 (4) 保证被积函数处处非负。若 $`o_*`$ 达到 $`L`$，则 $`r a_1\ge r(f_{o_*}+g_{o_*})=L-\beta g_{o_*}`$。从而

```math
D\ge H-KL,\qquad
D\ge 2(a_1-L)\ge \frac{2\beta(L-G)}r .
\tag{5}
```

逐项展开 $`g(O)`$ 时，先加入达到 $`G`$ 的动作。其边际为 $`G`$，之后每个动作 $`o`$ 的边际至多为 $`g_o/r`$。由递减边际还有 $`f(O)\le\sum_o f_o`$。因此 $`r h(O)\le U-\beta G`$。由于 $`K\ge1`$、$`D\ge0`$ 且 $`L\ge G`$，(5) 给出 $`(1-\beta/K)D\ge rD\ge\beta(L-G)`$。代入两项估计可得

```math
2H-rh(O)\ \ge\ D+\beta G\quad
\ge\ \beta L+\frac{\beta}{K}D\quad
\ge\ \frac{\beta}{K}H .
\tag{6}
```

除以 $`h(O)\gt 0`$，即得任取的贪心轨迹所满足的保证。

## 严格贪心的匹配实例

取一个满足 $`C(I)=K`$ 的标签子集 $`I`$。把 $`I`$ 中 $`K`$ 个名额的标签依次记为 $`\ell_1,\ldots,\ell_K`$，每个标签按其容量重复。再从 $`I`$ 外选 $`K`$ 个名额，记相应标签为 $`m_1,\ldots,m_K`$。由于 $`P-K\ge K`$，这些名额总能选到。对互异元素 $`u_i,v_i`$，指定贪心动作 $`(u_i,\ell_i)`$，并给 $`2K`$ 个比较动作 $`(u_i,m_i)`$、$`(v_i,\ell_i)`$ 各赋单位权重 $`w_o=1`$。其余 $`w_o=0`$。全体比较动作构成可行指派 $`O_{\rm cmp}`$。令

```math
g(A)=\frac{\sum_{o\in A}w_o-\beta\max_{o\in A} w_o}{r},
\qquad \max\varnothing=0.
\tag{7}
```

第一个单位权重动作被选入前，比较动作的边际为 $`1`$，之后为 $`1/r`$。其余动作边际为零。故 $`g`$ 单调且边际不减，任取两个相容的比较动作便可见证实际曲率 $`\beta`$。

安排贪心先取 $`K`$ 个指定动作，再用新元素上的 $`P-K`$ 个填充动作占满 $`I`$ 外的全部名额。沿此顺序给这 $`P`$ 个动作赋私有 $`f`$ 权重，前 $`K`$ 项为 $`1+\varepsilon_i`$，填充项为 $`\varepsilon_i`$，其中 $`\varepsilon_1\gt \cdots\gt \varepsilon_P\gt 0`$。另外添加两个元素，分别在 $`I`$ 中同一个标签上放置有值动作。每个动作有权为 $`q\eta`$ 的私有覆盖资源，另共享权为 $`\alpha\eta`$ 的资源，且 $`0\lt \eta\lt \varepsilon_P`$。其余 $`f`$ 权重为零。这样 $`f`$ 是私有权与这项覆盖函数之和。任意边际至少是单点值的 $`q`$ 倍。在全指派域上，以一个见证动作为背景加入另一个，可以达到倍数 $`q`$。因此实际曲率为 $`\alpha`$，含 $`\alpha=0`$。

在前 $`K`$ 步，所有还可行的比较动作边际至多为 $`1`$。递减的私有奖励使每个指定贪心动作都是唯一最大项。第 $`K`$ 步结束时，$`I`$ 中的标签都已满，所有 $`u_i`$ 都已占用，比较动作全部失活。随后填充动作依预定顺序严格领先，最终所有名额都填满。所得收益为

```math
h(S)=K+\sum_{i=1}^P\varepsilon_i,\qquad
h(O_{\rm cmp})=\frac{2K-\beta}{r}.
\tag{8}
```

令所有奖励趋于零，并在每个实例保持 $`\eta\lt \varepsilon_P`$。真实最优值至少为 $`h(O_{\rm cmp})`$，所以 (8) 与普适下界夹逼贪心比趋于 (2)。

## 特例和计算

三个标签的每个非平凡划分都有一侧只含一个标签。写 $`C_{\max}=\max_i C_i`$，可得 $`K=\min(C_{\max},P-C_{\max})`$。若 $`N`$ 个标签都取容量 $`n`$，则 $`K=n\lfloor N/2\rfloor`$，特别地，三个等容量标签给出 $`K=n`$。

当 $`\beta\gt 0`$ 时，式 (2) 随 $`K`$ 严格递减。若标签数 $`N`$ 随输入变化，容量使用二进制编码，则判定 $`K=P/2`$ 等价于整数等和划分问题。总容量为偶数的限制仍保留 NP 完全性，因为同时倍增所有容量不改变答案。因此即使把实际曲率固定为有理数对 $`(\alpha,\beta)=(0,1/2)`$，判定偶数总容量下 $`\Gamma(C;\alpha,\beta)`$ 是否等于 $`r/(2-2\beta/P)`$ 仍是弱 NP 完全问题。[Karp，*Reducibility Among Combinatorial Problems*](https://www2.seas.gwu.edu/~simhaweb/champalg/tsp/papers/KarpOriginal.pdf)

用索引 $`0,\ldots,\lfloor P/2\rfloor`$ 的布尔子集和表，可以在 $`O(NP)`$ 时间和 $`O(P)`$ 空间算出 $`K`$。初始只令零可达，逐个处理容量并按索引递减顺序更新，最终取最大的可达和。当 $`\beta=0`$ 时，在本定理的曲率范围内，式 (2) 对每个容量向量都等于 $`1/2`$。
