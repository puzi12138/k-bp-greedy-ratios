# Four branches at three slots per label

**English** · [简体中文](three-slot-four-branches.zh-CN.md)

For three labels of capacity three, let $`\Gamma_{3,3}(\alpha,\beta)`$ be the exact finite greedy ratio at the specified actual curvatures. Put $`q=1-\alpha`$, $`r=1-\beta`$, and $`\alpha_L=(\sqrt{3697}-41)/24`$. Use $`R_{\mathrm I},R_{\mathrm{II}},R_{\mathrm{III}},\beta_{12},\beta_{23}`$ from the companion proof. Its deadline inequalities and realization theorem also apply to the additional profile below. [Three-branch formula and matching constructions](three-slot-slice.md)

For $`41/50\le\alpha\le\alpha_L`$, put

```math
\begin{gathered}
\beta_0=\frac{\alpha(12\alpha^2+41\alpha-42)}{\alpha^3+12\alpha^2+33\alpha-48},\\
R_{\mathrm J}=\frac{3\alpha^2\beta-3\alpha^2+5\alpha\beta+6\alpha-44\beta+72}
{3\alpha^3+3\alpha^2-28\alpha+48}.
\end{gathered}
```

Then $`0\le\beta_0\lt \beta_{12}\lt \beta_{23}\lt \alpha`$, and for $`0\le\beta\lt 1`$

```math
\frac{r}{\Gamma_{3,3}(\alpha,\beta)}=
\begin{cases}
R_{\mathrm J},\qquad 0\le\beta\le\beta_0,\\
R_{\mathrm I},\qquad \beta_0\le\beta\le\beta_{12},\\
R_{\mathrm{II}},\qquad \beta_{12}\le\beta\le\beta_{23},\\
R_{\mathrm{III}},\qquad \beta_{23}\le\beta\lt 1 .
\end{cases}
\tag{A1}
```

The adjacent formulas agree at the switch points. At $`\alpha=\alpha_L`$, the first interval is the singleton $`\{0\}`$. The lower bounds hold for every tie rule, and strict greedy instances with the prescribed curvatures and capacities approach them. At $`\beta=1`$ the infimum is zero.

## The additional matching profile

Use the notation of (2) and the four cut bounds $`C_A,C_B,C_C,C_D`$ in (4) of the companion proof. Write $`\mu=1-\beta/\alpha`$ for $`0\le\beta\lt \alpha`$. A profile with the desired value is

```math
b'=(1,c,d,q,q(1-\alpha/2),q^2),\qquad
c=1-\alpha/6,\qquad d=\frac{24-2\alpha+\alpha^2}{6(4+\alpha)} .
\tag{A2}
```

This is nonincreasing. At the proposed prices $`b_5\lt qd\lt b_4=q`$ and $`b_6=qb_4`$. In particular all four cut bounds in (4) are tight at their indicated steps. The two first-step bounds agree since $`b_4=q b_1`$, and the second-step bound agrees with them because $`6c=6-\alpha`$. The fourth-step bound agrees with the first-step bounds by the definition of $`d`$. Two further upper bounds from (2) are

```math
\begin{gathered}
C_E=\alpha(b_1+b_2+b_3)+b_4-b_5+(\alpha/q)b_6,\\
C_F=\alpha(b_1+b_2+b_3+b_4)+b_5-b_6 .
\end{gathered}
\tag{A3}
```

At (A2) the first of these equals $`C_D`$ since $`b_6=qb_4`$. The second is the true fifth-step cut since $`b_6\ge qb_5`$, and equals $`C_D`$ since $`2b_5=(2-\alpha)b_4`$. The third-step cut exceeds the second by $`\alpha c+5(d-c)\gt 0`$. Indeed $`d-c=-\alpha(2-\alpha)/[3(4+\alpha)]`$, and $`c\gt 5(2-\alpha)/[3(4+\alpha)]`$ on the stated interval. The sixth-step cut exceeds the fifth by $`\alpha q^2/2\gt 0`$. All the other cuts are therefore also at least the common value. The sum of the row prices and the common shared weight are

```math
H'=\frac{3\alpha^3+3\alpha^2-28\alpha+48}{2(4+\alpha)},\qquad
W'=\frac{\alpha(36-7\alpha-3\alpha^2)}{2(4+\alpha)}.
```

The realizability of the minimum cut gives the value $`1+(3d-\beta+\mu W')/H'=R_{\mathrm J}`$. [Deadline realization and maximum shared weight](../k-bp-three-two-level.md)

## The matching bound

Set $`L=R_{\mathrm J}-1`$. Let $`M`$ be the matrix whose columns are the coefficients of $`b_1,\ldots,b_6`$ in $`C_A,\ldots,C_F`$, in that order. Its determinant is $`6\alpha(3\alpha^2+7\alpha-36)/q^2\ne0`$. Define $`w`$ by

```math
Mw=(L+\beta,\ L,\ L-3,\ L,\ L,\ L)^{\mathsf T}.
\tag{A4}
```

Evaluating the resulting identity at (A2) gives $`W'\sum_i w_i=LH'-3d+\beta=\mu W'`$, so $`\sum_i w_i=\mu`$. If $`w\ge0`$, the six cut bounds give $`3b_3-\beta b_1+\mu W\le LH`$ and establish $`R_{\mathrm J}`$ as a universal upper bound on the inverse coefficient.

Here is the sign check at both endpoints. Put $`D'=3\alpha^3+3\alpha^2-28\alpha+48`$, $`T=\alpha^3+12\alpha^2+33\alpha-48`$, and $`Z=12\alpha^2+41\alpha-42`$. The following are the values obtained from (A4).

| Weight | At $`\beta=0`$ | At $`\beta=\beta_0`$, times $`T`$ |
| --- | --- | --- |
| $`w_A`$ | $`-3(12\alpha^3+11\alpha^2-83\alpha+54)/(2D')`$ | $`105\alpha^2-185\alpha+81`$ |
| $`w_B`$ | $`(42\alpha^3+39\alpha^2-296\alpha+204)/(2D')`$ | $`(\alpha-1)(\alpha^2-110\alpha+102)`$ |
| $`w_C`$ | $`3(6-\alpha)/(2D')`$ | $`6\alpha^2+2\alpha-9`$ |
| $`w_D`$ | $`(24\alpha^3+40\alpha^2-165\alpha+90)/[2(\alpha-1)D']`$ | $`-(37\alpha-24)`$ |
| $`w_E`$ | $`-Z/D'`$ | $`0`$ |
| $`w_F`$ | $`Z/[2(\alpha-1)D']`$ | $`0`$ |

We have $`D'\gt 0`$, $`Z\le0`$, and $`T\lt 0`$. For the last sign, $`T`$ increases on $`[41/50,83/100]`$ and is negative at $`83/100`$. The cubic numerators before the factors in the first, second and fourth rows of the $`\beta=0`$ column are decreasing on the same interval. The first and fourth are negative at $`41/50`$, while the second is positive at $`83/100`$. All weights are thus nonnegative at $`\beta=0`$. In the last column the first expression is decreasing and negative at $`41/50`$, the factor $`\alpha^2-110\alpha+102`$ is positive by monotonicity and its value at $`83/100`$, and the third is increasing and negative at $`83/100`$. The fourth is negative throughout. The last column therefore gives four positive weights and two zeros after division by $`T`$. Since (A4) is affine in $`\beta`$, the upper bound holds throughout $`0\le\beta\le\beta_0`$.

At $`\beta_0`$, direct substitution gives $`R_{\mathrm J}=R_{\mathrm I}`$. With $`w_E=w_F=0`$, identity (A4) is exactly (6) of the companion proof with $`\nu=0`$. Its four weights, which are determined by (5) of that proof, thus have the required signs at $`\beta_0`$. The same weights satisfy the signs in the $`\beta_{12}`$ column of that proof on the larger interval starting at $`41/50`$. In particular, the denominator $`2\alpha^3+9\alpha^2+17\alpha-30`$ is negative, the weight $`w_D`$ is positive there, and $`w_C=0`$. In (5) the weight $`w_C`$ is affine with $`w_C\gt 0`$ at zero and $`w_C=0`$ at $`\beta_{12}\gt 0`$. Its positive value at $`\beta_0`$ implies $`\beta_0\lt \beta_{12}`$. The positive $`w_D`$ at $`\beta_{12}`$ gives $`r/q\gt R_{\mathrm{II}}`$ there and hence $`\beta_{12}\lt \beta_{23}`$, as in the companion proof. All four weights and $`\nu`$ retain their signs on $`[\beta_0,\beta_{12}]`$ by affinity. The matching profile (3) of that proof gives $`R_{\mathrm I}`$ throughout this interval. Its cut tests remain valid here, since $`q\lt b_2=b_3=c`$, $`q^2\le b_6\le b_5=qc`$, and $`b_6\ge qb_5`$.

The end of the second interval gives $`R_{\mathrm{II}}`$ at $`\beta_{12}`$. At $`\beta_{23}`$, the same first-cut estimate and odd-label criterion as in the companion proof give $`R_{\mathrm{III}}=R_{\mathrm{II}}`$, since $`20\alpha\gt 15`$. Interpolating the upper bounds at these two points proves the middle interval and the two-level profile is the matching input. The argument for $`R_{\mathrm{III}}`$ applies above $`\beta_{23}`$, including at $`\beta\ge\alpha`$ where the first-column deduction and the deadline inequality bound every comparison column. [First-cut estimate and curvature endpoints](three-slot-slice.md) · [Odd-label criterion](../k-bp-finite-parity.md)

At $`\alpha=41/50`$, all four intervals have positive length. Their switch points are

```math
\beta_0=\frac{31898}{1539979},\qquad
\beta_{12}=\frac{67281}{139151},\qquad
\beta_{23}=\frac{32}{47}.
```

The greedy ratio at the first switch, where $`R_{\mathrm J}`$ and $`R_{\mathrm I}`$ agree, is $`1508081/3975450`$.

[Companion proof for higher $`\alpha`$](three-slot-slice.md)
