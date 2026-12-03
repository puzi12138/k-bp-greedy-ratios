# The three-label, three-slot greedy ratio

**English** · [简体中文](three-slot-slice.zh-CN.md)

Each element can receive at most one label, and each of the three labels has capacity three. Greedy chooses a feasible action of largest current marginal gain for $`h=f+g`$, where $`f`$ and $`g`$ are normalized and monotone, with decreasing and increasing marginals on compatible extensions, respectively. Let $`\Gamma_{3,3}(\alpha,\beta)`$ be the infimum of greedy value divided by a positive optimum over finite instances and all tie choices at the specified actual curvatures.

## Exact formula

Set

```math
\alpha_L=\frac{\sqrt{3697}-41}{24},\qquad
\alpha_U=\frac{\sqrt{15}}{2}-1,\qquad
q=1-\alpha,\qquad r=1-\beta .
```

For $`\alpha_L\le\alpha\le\alpha_U`$, write

```math
\begin{gathered}
c=1-\alpha/6,\qquad
H_*=(2\alpha^3+3\alpha^2-25\alpha+36)/6,\qquad
W_*=\alpha(23-5\alpha-2\alpha^2)/6,\\ R_{\mathrm I}=1+\frac{3c-\beta+(1-\beta/\alpha)W_*}{H_*},\qquad
R_{\mathrm{II}}=\frac{3-4\beta/3}{1+q},\qquad
R_{\mathrm{III}}=2-\beta/3,\\ \beta_{12}=\frac{3\alpha(4\alpha^2+8\alpha-11)}{2\alpha^3+9\alpha^2+17\alpha-30},\qquad
\beta_{23}=\frac{3(2\alpha-1)}{2+\alpha}.
\end{gathered}
```

Then $`0\le\beta_{12}\lt \beta_{23}\lt \alpha`$, and the inverse coefficient is

**(1)**

```math
\frac{r}{\Gamma_{3,3}(\alpha,\beta)}=
\begin{cases}
R_{\mathrm I},\qquad 0\le\beta\le\beta_{12},\\ R_{\mathrm{II}},\qquad \beta_{12}\le\beta\le\beta_{23},\\ R_{\mathrm{III}},\qquad \beta_{23}\le\beta\lt 1 .
\end{cases}
```

For $`\alpha_U\le\alpha\le1`$, use only $`R_{\mathrm{II}}`$ on $`0\le\beta\le\beta_{23}`$ and $`R_{\mathrm{III}}`$ on $`\beta_{23}\le\beta\lt 1`$, with the same formula for $`\beta_{23}`$. At $`\alpha=\alpha_U`$ the first interval in (1) consists of $`\beta=0`$. At $`\alpha=1`$ one has $`\beta_{23}=1`$. For every $`\alpha`$, the infimum at $`\beta=1`$ is zero. Each bound applies to all tie rules. Strict greedy instances with the given integer capacities and actual curvatures approach the value.

## Deadline inequalities

For $`0\le\beta\lt \alpha\lt 1`$, put $`\mu=1-\beta/\alpha`$. The exact finite deadline theorem uses six nonincreasing, nonnegative row prices $`b_1,\ldots,b_6`$, one comparison column due on each row, and three further columns due on row 3. Let $`H=\sum_i b_i\gt 0`$. For column $`o`$ of deadline $`d_o`$, write $`p_o=b_{d_o}`$. The maximal effective comparison value at these prices is

**(2)**

```math
V_\beta=H+3b_3-\beta b_1+\mu W,\qquad
W=\min_{1\le e\le6}
\left[
\alpha\sum_{h\lt e}b_h+
\sum_o\min\{(b_e-p_o)_+,(\alpha/q)p_o\}
\right].
```

The minimum is realizable as shared weight. It is enough to select the lowest $`W`$ units of height from the disjoint intervals $`[p_o,p_o/q]`$ and then pay for the selected units in decreasing height order with the chronological row supplies. For each row $`e`$, the cut guarantees that all selected units above $`b_e`$ are paid before $`e`$, including every unit in a column due at $`e`$. After assigning singleton weights $`x_o=l_o/\alpha`$ and $`y_o=p_o-ql_o/\alpha`$ for selected column length $`l_o`$, the deadline theorem gives strict matching instances by its usual vanishing perturbation and curvature witnesses. In the opposite direction it extracts a valid table from every greedy trajectory. Consequently $`r/\Gamma_{3,3}=\sup_b V_\beta/H`$. The two published proofs give the full extraction, realization and elimination statements. [Finite deadline theorem](../k-bp-fixed-n-directions/serial.md) · [Two-price criterion, §1](../k-bp-three-two-level.md)

## The first branch

The matching prices are

**(3)**

```math
b^*=(1,c,c,q,qc,q^2(1+\alpha/3)).
```

Let $`s=\alpha/q`$. Four globally valid upper bounds on $`W`$ arise from (2) by replacing each minimum by one of its arguments.

**(4)**

```math
\begin{gathered}
C_A=6b_1-b_2-4b_3-b_4+s(b_5+b_6),\\ C_B=5b_1-b_2-4b_3+s(b_4+b_5+b_6),\\ C_C=\alpha b_1+5b_2-4b_3-b_4+s(b_5+b_6),\\ C_D=\alpha(b_1+b_2+b_3)+2b_4-b_5-b_6 .
\end{gathered}
```

The first two use $`e=1`$ with its two terms for deadline 4, the third uses $`e=2`$, and the fourth uses $`e=4`$. At (3) the first two are equal because $`b_4=qb_1`$, and the third is tight against them because $`b_2=(1-\alpha/6)b_1`$. All the selected arguments attain their respective minima. Their common value equals $`C_D`$, which is $`W_*`$. The true cuts at rows 3, 5 and 6 exceed the preceding true cuts by $`\alpha c`$, $`2\alpha q/3`$ and $`\alpha q^2/2`$, respectively. Thus the minimum in (2) is $`W_*`$, and summing (3) gives $`H_*`$. Substitution yields $`V_\beta/H_*=R_{\mathrm I}`$.

For a universal upper bound, let $`L=R_{\mathrm I}-1`$ and take the following weights.

**(5)**

```math
\begin{gathered}
w_D=\alpha\mu-qL,\qquad
w_B=q(L+\mu-3w_D),\\ w_A=\frac{L-\alpha\mu+\beta-(5-\alpha)w_B}{6-\alpha},\qquad
w_C=\mu-w_A-w_B-w_D,\\ \nu=L+\mu-6w_C-(1+\alpha)w_D .
\end{gathered}
```

These choices give the exact identity

**(6)**

```math
3b_3-\beta b_1+\sum_{i\in\{A,B,C,D\}}w_i C_i
= LH-\nu(b_2-b_3).
```

The equations for $`w_D,w_B,w_A`$ match the coefficients at $`b_5,b_6`$, $`b_4`$ and $`b_1`$, and $`\nu`$ matches that at $`b_2`$. Evaluating at (3), where all four $`C_i`$ equal $`W_*`$, verifies the remaining $`b_3`$ coefficient. Since the weights sum to $`\mu`$, (6) proves $`V_\beta\le R_{\mathrm I}H`$ whenever all four $`w_i`$ and $`\nu`$ are nonnegative.

Here is the endpoint sign check. Put $`D_0=6H_*`$ and $`D=2\alpha^3+9\alpha^2+17\alpha-30`$. The entries in the first column are multiplied by $`D_0`$ and those in the second by $`D`$.

| Quantity | At $`\beta=0`$, times $`D_0`$ | At $`\beta=\beta_{12}`$, times $`D`$ |
| --- | --- | --- |
| $`w_A`$ | $`-3(30\alpha^2-60\alpha+29)`$ | $`15(\alpha-1)(4\alpha-3)`$ |
| $`w_B`$ | $`(\alpha-1)(2\alpha^2+107\alpha-108)`$ | $`(\alpha-1)(2\alpha^2-61\alpha+57)`$ |
| $`w_C`$ | $`-3(4\alpha^2+8\alpha-11)`$ | $`0`$ |
| $`w_D`$ | $`2(17\alpha-9)`$ | $`-5(4\alpha-3)`$ |
| $`\nu`$ | $`3(12\alpha^2+41\alpha-42)`$ | $`3(6\alpha^2+2\alpha-9)`$ |

Here $`D_0\gt 0`$ by (3), and $`D\lt 0`$ throughout the stated interval by its monotonicity and its sign at $`\alpha=47/50`$. We have $`41/50\lt \alpha_L\le\alpha\le\alpha_U\lt 47/50`$. In the first column $`30\alpha^2-60\alpha+29=30q^2-1\lt 0`$, $`2\alpha^2+107\alpha-108\lt 0`$ by evaluation at $`47/50`$, and the remaining signs follow from the defining roots and $`17\alpha\gt 9`$. In the second column $`2\alpha^2-61\alpha+57\gt 0`$ and $`6\alpha^2+2\alpha-9\lt 0`$, both by monotonicity on this interval and evaluation at $`47/50`$. All entries therefore have the required sign. The weights and $`\nu`$ are affine in $`\beta`$, so (6) holds throughout $`[0,\beta_{12}]`$.

Algebra gives $`R_{\mathrm I}=R_{\mathrm{II}}`$ at $`\beta_{12}`$, and $`R_{\mathrm{II}}=R_{\mathrm{III}}`$ at $`\beta_{23}`$. The sign of $`D`$ and the definition of $`\alpha_U`$ give $`\beta_{12}\ge0`$. At $`\beta_{12}`$, the weights sum to $`\mu\gt 0`$ since $`w_D\gt 0`$. In fact $`w_D=\alpha\mu-q(R_{\mathrm{II}}-1)\gt 0`$ there, or $`r/q\gt R_{\mathrm{II}}`$. The affine function $`r/q-R_{\mathrm{II}}`$ of $`\beta`$ is strictly decreasing and vanishes at $`\beta_{23}`$. Thus $`\beta_{12}\lt \beta_{23}`$. The inequality $`\beta_{23}\lt \alpha`$ follows from $`\alpha-\beta_{23}=(1-\alpha)(3-\alpha)/(2+\alpha)`$.

## The remaining branches and endpoints

At $`\beta\ge\beta_{23}`$ with $`\beta\lt \alpha\lt 1`$ we have $`r/q\le R_{\mathrm{III}}`$. For the two-label, three-slot deadline table the coefficient is $`R_{\mathrm{III}}`$ whenever $`2R_{\mathrm{III}}\le5\beta/\alpha`$. This is the first-cut bound of the published two-price proof. At $`\beta_{23}`$ the difference $`5\beta/\alpha-2R_{\mathrm{III}}`$ equals $`(20\alpha-15)/[\alpha(2+\alpha)]\gt 0`$, and increases with $`\beta`$. Adding the third label leaves the value unchanged by the finite odd-label criterion. The profile with three unit prices, three zero prices and unit complementarity on the six early columns attains $`R_{\mathrm{III}}`$. [First-cut bound, §4](../k-bp-three-two-level.md) · [Finite odd-label criterion](../k-bp-finite-parity.md)

For the middle interval $`[\beta_{12},\beta_{23}]`$, both endpoints have coefficient $`R_{\mathrm{II}}`$. At fixed $`\alpha`$ the right side of (2) is affine in $`\beta`$ for every price vector, so its supremum after division by $`H`$ is convex. Interpolating the two endpoint bounds gives $`R_{\mathrm{II}}`$ as an upper bound throughout the interval. The price vector $`(1,1,1,q,q,q)`$ attains $`R_{\mathrm{II}}`$ throughout, which proves equality. If $`\alpha_U\le\alpha\lt 1`$, the published two-price test at $`\beta=0`$ has $`B_0=R_{\mathrm{II}}`$, $`t_0=3q/(1+q)\le1`$ and

```math
P(t_0)=\frac{11-8\alpha-4\alpha^2}{1+q}\le0.
```

Interpolation between $`\beta=0`$ and $`\beta=\beta_{23}`$ gives the claimed two-interval formula for this range of $`\alpha`$. At $`\beta\ge\alpha`$ with $`\beta\lt 1`$, the column bound $`rx_o+y_o\le p_o`$ from the finite deadline theorem gives $`V_\beta\le H+3b_3-\beta b_1\le(2-\beta/3)H`$ after setting the first column's $`y_o`$ to $`b_1`$. The matching profile is the same as for $`R_{\mathrm{III}}`$.

At $`\alpha=1`$ and $`\beta\lt 1`$, if $`\ell_o`$ is the shared weight in column $`o`$, then $`rx_o+y_o\le r\ell_o+p_o`$ by the deadline and column budget. Since $`\sum_o\ell_o\le H`$, the same maximum-singleton deduction gives $`V_\beta\le(2+r-\beta/3)H`$. At prices $`(1,1,1,0,0,0)`$, give each early column unit complementarity and each late column one unit of coverage supplied by a different early row. This attains the bound. The zero ratio at $`\beta=1`$ follows from the pure complementarity construction at any prescribed capacities. [Curvature endpoints, §6](../k-bp-three-two-level.md)

## A rational slice

For $`\alpha=9/10`$, the switch points and all three inverse coefficients simplify to

```math
\beta_{12}=\frac{63}{248},\qquad
\beta_{23}=\frac{24}{29},\qquad
R_{\mathrm I}=\frac{190}{69}-\frac{5720}{4347}\beta,\qquad
R_{\mathrm{II}}=\frac{30}{11}-\frac{40}{33}\beta,\qquad
R_{\mathrm{III}}=2-\frac{\beta}{3}.
```

The ratios at the switches are $`37/120`$ and $`1/10`$, respectively. At $`\beta=1/5`$ the matching prices are $`(1,17/20,17/20,1/10,17/200,13/1000)`$. The exact ratio is

```math
\Gamma_{3,3}(9/10,1/5)=\frac{8694}{27065}=0.3212266765\ldots .
```

For $`41/50\le\alpha\le\alpha_L`$, a fourth price profile gives an additional interval at low $`\beta`$. [Four-branch extension](three-slot-four-branches.md)
