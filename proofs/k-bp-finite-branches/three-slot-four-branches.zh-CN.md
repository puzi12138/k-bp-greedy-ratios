# 三标签各三名额的四分支公式

[English](three-slot-four-branches.md) · **简体中文**

记 $`\Gamma_{3,3}(\alpha,\beta)`$ 为三个标签各有三个名额、固定实际曲率时的有限贪心紧比。令 $`q=1-\alpha`$、$`r=1-\beta`$、$`\alpha_L=(\sqrt{3697}-41)/24`$。沿用配套证明中的 $`R_{\mathrm I},R_{\mathrm{II}},R_{\mathrm{III}},\beta_{12},\beta_{23}`$。其中的截止不等式及实现定理也适用于下文的新增价格向量。[三分支公式与匹配构造](three-slot-slice.zh-CN.md)

对 $`41/50\le\alpha\le\alpha_L`$，令

```math
\begin{gathered}
\beta_0=\frac{\alpha(12\alpha^2+41\alpha-42)}{\alpha^3+12\alpha^2+33\alpha-48},\\ R_{\mathrm J}=\frac{3\alpha^2\beta-3\alpha^2+5\alpha\beta+6\alpha-44\beta+72}
{3\alpha^3+3\alpha^2-28\alpha+48}.
\end{gathered}
```

此时 $`0\le\beta_0\lt \beta_{12}\lt \beta_{23}\lt \alpha`$。对 $`0\le\beta\lt 1`$，有

**(A1)**

```math
\frac{r}{\Gamma_{3,3}(\alpha,\beta)}=
\begin{cases}
R_{\mathrm J},\qquad 0\le\beta\le\beta_0,\\ R_{\mathrm I},\qquad \beta_0\le\beta\le\beta_{12},\\ R_{\mathrm{II}},\qquad \beta_{12}\le\beta\le\beta_{23},\\ R_{\mathrm{III}},\qquad \beta_{23}\le\beta\lt 1 .
\end{cases}
```

相邻两个公式在切换点取同值。当 $`\alpha=\alpha_L`$ 时，第一个区间缩为单点 $`\{0\}`$。下界对每种平局规则成立。同一实际曲率和容量下，严格贪心实例逼近这些下界。当 $`\beta=1`$ 时下确界为零。

## 新分支的匹配价格

沿用配套证明式 (2) 及式 (4) 的切口 $`C_A,C_B,C_C,C_D`$。当 $`0\le\beta\lt \alpha`$ 时记 $`\mu=1-\beta/\alpha`$。新分支的匹配向量为

**(A2)**

```math
b'=(1,c,d,q,q(1-\alpha/2),q^2),\qquad
c=1-\alpha/6,\qquad d=\frac{24-2\alpha+\alpha^2}{6(4+\alpha)} .
```

价格非增，且 $`b_5\lt qd\lt b_4=q`$、$`b_6=qb_4`$，所以式 (4) 所用自变量都取到各步所要求的最小值。由 $`b_4=q b_1`$ 得第一步的两个切口上界相等，由 $`6c=6-\alpha`$ 得第二步切口与它们相等。$`d`$ 的定义使第四步切口也与它们相等。式 (2) 另给出两个上界

**(A3)**

```math
\begin{gathered}
C_E=\alpha(b_1+b_2+b_3)+b_4-b_5+(\alpha/q)b_6,\\ C_F=\alpha(b_1+b_2+b_3+b_4)+b_5-b_6 .
\end{gathered}
```

在式 (A2) 上，因 $`b_6=qb_4`$，有 $`C_E=C_D`$。因 $`b_6\ge qb_5`$，$`C_F`$ 是第五步的真实切口。由 $`2b_5=(2-\alpha)b_4`$ 得 $`C_F=C_D`$。第三步切口比第二步增加 $`\alpha c+5(d-c)\gt 0`$，因为 $`d-c=-\alpha(2-\alpha)/[3(4+\alpha)]`$ 且所用区间内 $`c\gt 5(2-\alpha)/[3(4+\alpha)]`$。第六步切口比第五步增加 $`\alpha q^2/2\gt 0`$。因此其余切口都不小于上述共同值。行价格和与最大共享量分别为

```math
H'=\frac{3\alpha^3+3\alpha^2-28\alpha+48}{2(4+\alpha)},\qquad
W'=\frac{\alpha(36-7\alpha-3\alpha^2)}{2(4+\alpha)}.
```

最小切口可实现，因此该价格向量达到 $`1+(3d-\beta+\mu W')/H'=R_{\mathrm J}`$。[截止表的实现与最大共享量](../k-bp-three-two-level.zh-CN.md)

## 匹配上界

令 $`L=R_{\mathrm J}-1`$。取 $`M`$ 的各列依次为 $`C_A,\ldots,C_F`$ 中 $`b_1,\ldots,b_6`$ 的系数。其行列式为 $`6\alpha(3\alpha^2+7\alpha-36)/q^2\ne0`$。令 $`w`$ 满足

**(A4)**

```math
Mw=(L+\beta,\ L,\ L-3,\ L,\ L,\ L)^{\mathsf T}.
```

将式 (A2) 代入得到 $`W'\sum_i w_i=LH'-3d+\beta=\mu W'`$，即 $`\sum_i w_i=\mu`$。若 $`w\ge0`$，用这六个切口上界可得 $`3b_3-\beta b_1+\mu W\le LH`$，所以 $`R_{\mathrm J}`$ 是普适的倒数系数上界。

令 $`D'=3\alpha^3+3\alpha^2-28\alpha+48`$、$`T=\alpha^3+12\alpha^2+33\alpha-48`$、$`Z=12\alpha^2+41\alpha-42`$。两个端点的权重由式 (A4) 算得如下。

| 权重 | $`\beta=0`$ 时 | $`\beta=\beta_0`$ 时乘以 $`T`$ |
| --- | --- | --- |
| $`w_A`$ | $`-3(12\alpha^3+11\alpha^2-83\alpha+54)/(2D')`$ | $`105\alpha^2-185\alpha+81`$ |
| $`w_B`$ | $`(42\alpha^3+39\alpha^2-296\alpha+204)/(2D')`$ | $`(\alpha-1)(\alpha^2-110\alpha+102)`$ |
| $`w_C`$ | $`3(6-\alpha)/(2D')`$ | $`6\alpha^2+2\alpha-9`$ |
| $`w_D`$ | $`(24\alpha^3+40\alpha^2-165\alpha+90)/[2(\alpha-1)D']`$ | $`-(37\alpha-24)`$ |
| $`w_E`$ | $`-Z/D'`$ | $`0`$ |
| $`w_F`$ | $`Z/[2(\alpha-1)D']`$ | $`0`$ |

有 $`D'\gt 0`$、$`Z\le0`$ 和 $`T\lt 0`$。最后一个符号来自 $`T`$ 在 $`[41/50,83/100]`$ 上递增且在 $`83/100`$ 处为负。第一数据列前三个三次式分别出现于第 1、2、4 行，它们在同一区间均递减。第 1、4 行的三次式在 $`41/50`$ 为负，第 2 行的三次式在 $`83/100`$ 仍为正。因此 $`\beta=0`$ 时六权都非负。最后一列首项递减且在 $`41/50`$ 为负，因子 $`\alpha^2-110\alpha+102`$ 由单调性和 $`83/100`$ 处的值知为正，第三项递增且在 $`83/100`$ 为负，第四项在全区间为负。除以 $`T`$ 后得到前四权为正、后两权为零。由于式 (A4) 的解关于 $`\beta`$ 仿射，这就证明了整个 $`0\le\beta\le\beta_0`$ 的上界。

在 $`\beta_0`$ 代入可得 $`R_{\mathrm J}=R_{\mathrm I}`$。由于 $`w_E=w_F=0`$，式 (A4) 给出的恒等式正是配套证明的式 (6)，其中 $`\nu=0`$。该证明式 (5) 给出相同的四权，所以它们在 $`\beta_0`$ 符号正确。其 $`\beta_{12}`$ 列的符号检验可延伸至 $`41/50`$。分母 $`2\alpha^3+9\alpha^2+17\alpha-30`$ 为负，在 $`\beta_{12}`$ 有 $`w_D\gt 0`$、$`w_C=0`$。式 (5) 的 $`w_C`$ 关于 $`\beta`$ 仿射，在零点的值为正，在 $`\beta_{12}\gt 0`$ 为零。其在 $`\beta_0`$ 的值为正，故 $`\beta_0\lt \beta_{12}`$。在 $`\beta_{12}`$ 的 $`w_D\gt 0`$ 给出 $`r/q\gt R_{\mathrm{II}}`$，从而 $`\beta_{12}\lt \beta_{23}`$。四权和 $`\nu`$ 的仿射性确保它们在 $`[\beta_0,\beta_{12}]`$ 上均非负。配套证明式 (3) 的价格实现 $`R_{\mathrm I}`$。其中 $`q\lt b_2=b_3=c`$、$`q^2\le b_6\le b_5=qc`$、$`b_6\ge qb_5`$，所以其切口检验在此区间同样成立。

第二个区间的右端为 $`\beta_{12}`$，此处已证 $`R_{\mathrm I}=R_{\mathrm{II}}`$。因 $`20\alpha\gt 15`$，配套证明的首切口估计及奇偶判据同样给出 $`\beta_{23}`$ 处的 $`R_{\mathrm{III}}=R_{\mathrm{II}}`$。插值两个端点的上界，并用两档价格匹配，得到中间区间。大于 $`\beta_{23}`$ 时继续用 $`R_{\mathrm{III}}`$ 的证明。在 $`\beta\ge\alpha`$ 时，首列扣项与每列的截止不等式给出相同系数。[首步切口估计及曲率边界](three-slot-slice.zh-CN.md) · [有限奇偶判据](../k-bp-finite-parity.zh-CN.md)

取 $`\alpha=41/50`$，四个区间都有正长度，三个切换点为

```math
\beta_0=\frac{31898}{1539979},\qquad
\beta_{12}=\frac{67281}{139151},\qquad
\beta_{23}=\frac{32}{47}.
```

在第一个切换点，$`R_{\mathrm J}`$ 与 $`R_{\mathrm I}`$ 相等，贪心紧比为 $`1508081/3975450`$。

[较大 $`\alpha`$ 的配套证明](three-slot-slice.zh-CN.md)
