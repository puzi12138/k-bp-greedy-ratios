# Exact finite ratios under capacity dilation at submodular curvature one

[简体中文](dilation.zh-CN.md) · [Theorems and reproduction](REPRODUCE.md)

Each element can receive at most one of $`N\ge2`$ labels. The normalized, monotone objective is $`f+g`$, with nonincreasing $`f`$ marginals and nondecreasing $`g`$ marginals along compatible extensions. Curvatures are measured on the full legal assignment domain. Let $`\Gamma(C;1,\beta)`$ be the infimum of the greedy value divided by the positive optimum over finite instances with prescribed positive integer capacities $`C=(C_1,\ldots,C_N)`$ and actual curvatures $`(1,\beta)`$. The infimum includes every tie choice. Fix $`0\le\beta\lt 1`$ and write $`r=1-\beta`$.

Put $`P=\sum_i C_i`$, $`C(I)=\sum_{i\in I}C_i`$ and $`S=\max\{C(I):3C(I)\le P\}`$. A pair of nested label sets $`I\subseteq J`$ satisfies the capacity condition if

**(1)**

```math
C(I)\le P/3\le C(J)\le P/2,\qquad 3C(J)\le P+C(I).
```

**Theorem.** Suppose $`S\gt 0`$ and no nested pair satisfies (1). For every positive integer $`k`$, the following sufficient condition gives the exact finite ratio.

**(2)**

```math
kS\ge\beta\max\left\{4P^2+2P+1,\frac{2P}{r}\right\}
\quad\Longrightarrow\quad
\Gamma(kC;1,\beta)=\frac{r}{\,2+r-\beta/(kS)\,}.
```

The guarantee holds under every greedy tie rule. Strictly greedy instances approach the bound with capacities $`kC`$ and actual curvatures $`(1,\beta)`$. If $`\beta\gt 0`$ and the inequality in (2) is strict, every maximizing serial price sequence normalized to first price one has price one on the first $`kS`$ steps and zero thereafter. For $`N\ge3`$, the smallest capacity is at most $`P/3`$, so $`S\gt 0`$. For two labels, $`S\gt 0`$ holds exactly when the smaller capacity is at most $`P/3`$.

## Bounds from a cut between saturation steps

Work first with an arbitrary positive integer capacity vector $`A=(A_1,\ldots,A_N)`$ with total $`Q=\sum_i A_i`$. Let $`\sigma=\max\{A(I):3A(I)\le Q\}`$ and assume the capacity condition (1), evaluated using $`A,Q`$, fails. The finite serial deadline theorem upper-bounds the inverse greedy coefficient by the largest ratio over all serial label orders, including orders with relaxed deadlines and original instances in which a comparison action also belongs to the greedy assignment. In a serial order each step contributes a comparison deadline. When a label fills, its capacity contributes additional deadlines at that step. Keep the earliest $`Q`$ deadlines and let $`M(t)`$ count how many have passed by the end of step $`t`$. Let $`D`$ be the last retained deadline. The completed labels use at most $`t`$ slots, so $`M(t)\le2t`$. [Finite serial deadline theorem](../k-bp-fixed-n-directions/serial.md)

Let the nonincreasing row prices be $`b_1,\ldots,b_D`$ with $`b_1=1`$. Write $`u_t=b_t-b_{t+1}`$ with $`b_{D+1}=0`$, so $`\sum_t u_t=1`$. A comparison column $`o`$ due at $`d_o`$ has deadline price $`p_o=b_{d_o}`$. At curvature one it can have complementary singleton $`p_o`$ and coverage singleton equal to the amount of sharing it receives. To see this, let its original singleton sum be $`a_o`$. If $`a_o\lt p_o`$, assign zero coverage and complementary singleton $`p_o`$. Otherwise retain the earliest $`a_o-p_o`$ units of incoming coverage. The quote on the deadline ensures that amount exists, and every earlier quote requires at most that much. Replace the coverage singleton by $`a_o-p_o`$ and the complementary singleton by $`p_o`$. The effective comparison contribution $`a_o-\beta x_o`$ cannot decrease when its old coverage singleton $`x_o`$ is reduced at fixed $`a_o`$. A first-step column can first be given complementary singleton one and zero coverage. Its unpenalized contribution increases by at least $`\beta(1-y_o)`$ from old complementary singleton $`y_o`$, enough to offset the possible increase in the maximum-singleton penalty. The standardized columns therefore have penalty $`\beta`$.

Write $`W`$ for the maximum shared coverage at these prices. The greedy price sum $`H`$, total comparison deadline price $`B`$, and nonnegative losses $`L,U`$ give

**(3)**

```math
\begin{aligned}
H&=\sum_{t=1}^{D}t u_t,\qquad B=\sum_{t=1}^{D}M(t)u_t,\\ L(t)&=2t-M(t),\qquad L=2H-B=\sum_{t=1}^{D}L(t)u_t,\qquad U=H-W,\\ R&=\frac{B-\beta+rW}{H}=2+r-\frac{\beta+L+rU}{H}.
\end{aligned}
```

At step $`v+1`$, for $`0\le v\lt D`$, a column can still require at most $`(b_{v+1}-p_o)_+`$ units of sharing. For $`d_o\le v`$ its sharing is already complete, while for $`d_o\gt v`$ the quote on step $`v+1`$ bounds its remaining sharing. Thus the sum of the first $`v`$ row budgets and these residual allowances bounds $`W`$. The coefficient of $`u_t`$ in the first term is $`\min(t,v)`$. Its coefficient in the second term is $`Q-M(t)`$ if $`t\gt v`$, and zero otherwise. Subtract the resulting bound from $`H`$ to obtain

**(4)**

```math
\begin{aligned}
W &\le \sum_{h=1}^{v}b_h+\sum_o(b_{v+1}-p_o)_+,\\ U &\ge \sum_{t\gt v}\bigl(3t-Q-v-L(t)\bigr)u_t.
\end{aligned}
```

For $`v\ge D`$ the second inequality holds because its sum is empty and $`U\ge0`$.

No subset has total exactly $`Q/3`$, since such a subset could serve as both sets in (1). For a serial order $`\pi`$, let $`s_\pi,j_\pi`$ be the successive completed capacities strictly below and above $`Q/3`$. The empty prefix is allowed. If $`j_\pi\le Q/2`$, the failure of (1) gives $`3j_\pi\gt Q+s_\pi`$. If $`j_\pi\gt Q/2`$, this follows from $`s_\pi\lt Q/3`$. Consequently the following margin is positive.

**(5)**

```math
\eta=\min_{\pi}\frac{\min\{j_\pi-s_\pi,\;3j_\pi-Q-s_\pi\}}{Q},\qquad
A_\eta=1+\frac{2}{\eta}+\frac{4}{\eta^2},\qquad B_\eta=\frac{2}{\eta}.
```

Fix one order and abbreviate its two capacities as $`s,j`$. Choose $`v=s+\lfloor\eta Q/2\rfloor\lt j`$. For $`s\lt t\lt j`$, no further label has filled, so $`L(t)\ge t-s`$. For $`v\lt t\lt j`$, this gives $`L(t)\gt \eta Q/2`$, and hence $`3t-Q-v\ge-Q\ge-(2/\eta)L(t)`$. For $`t\ge j`$, one has $`3t-Q-v\ge \eta Q/2\ge(\eta/2)(t-s)`$, using $`t\le Q`$. Insert these bounds into (4) and sum the subtracted $`L(t)`$ terms with their weights $`u_t`$. This gives $`\sum_{t\ge j}(t-s)u_t\le (2/\eta)[U+(1+2/\eta)L]`$. Also $`\sum_{s\lt t\lt j}(t-s)u_t\le L`$, while $`t\le s`$ contributes a nonpositive amount to $`H-s`$. Since $`s\le\sigma`$,

**(6)**

```math
H\le \sigma+A_\eta L+B_\eta U.
```

Equations (3) and (6) now show that

**(7)**

```math
\sigma\ge\beta\max\{A_\eta,\;B_\eta/r\}
\quad\Longrightarrow\quad
\beta H\le \sigma(\beta+L+rU).
```

Under this condition, $`R\le 2+r-\beta/\sigma`$ for all serial orders. If $`A=kC`$, the integers $`j_\pi-s_\pi`$ and $`3j_\pi-Q-s_\pi`$ are positive multiples of $`k`$. Therefore $`\eta\ge 1/P`$ and $`\sigma=kS`$, giving the upper bound in (2) by the serial theorem. If (2) is strict and $`\beta\gt 0`$, equality in the inverse coefficient forces $`L=U=0`$ and $`H=kS`$. The bounds on both ranges $`s\lt t\lt j`$ and $`t\ge j`$ then force $`u_t=0`$ for all $`t\gt s`$. Since $`s\le kS`$, the mean $`H=kS`$ forces all weight onto $`t=s=kS`$. This proves the claimed equality structure.

## Matching instances at the prescribed capacities

Whenever $`\sigma\gt 0`$, choose labels with total capacity $`\sigma`$. On these labels schedule $`\sigma`$ greedy actions, each covering a separate unit resource. On each greedy element place a comparison action with a label from the complement. For every slot of the selected labels place a second comparison action on a fresh element. These $`2\sigma`$ comparison actions have complementary singleton one and no coverage. Use another $`\sigma`$ complementary-label slots for independent comparison actions that each share one of the greedy resources and have zero complementary singleton. The outside labels have $`Q-\sigma\ge2\sigma`$ slots, so the comparison is feasible. For complementary singleton weights $`y_a`$, take

**(8)**

```math
g(X)=\frac{\sum_{a\in X}y_a-\beta\max_{a\in X}y_a}{r},\qquad
\max_{a\in\varnothing}y_a=0.
```

Along the scheduled greedy path, the background has complementary weight zero. Each remaining comparison action has marginal at most one during the initial block. When that block ends, all positive complementary actions have been blocked by occupied elements or saturated labels. All remaining coverage has already been collected. Fill the remaining capacities on fresh elements. Give the prescribed actions strictly decreasing positive modular bonuses in $`f`$, with the total tending to zero. The scheduled choice then strictly beats every feasible competitor at every step. Each shared comparison resource gives a positive coverage singleton with zero marginal after its paired greedy action, witnessing actual submodular curvature one. Two compatible unit complementary actions witness the complementary curvature, since the marginal of the second is $`1/r`$ after the first. The greedy value tends to $`\sigma`$, and the feasible comparison has $`r(f+g)`$ value $`2\sigma-\beta+r\sigma`$. Combined with (7), this proves the exact ratio.

## Stability under integer rounding

Let $`A^{(m)}`$ be any sequence of positive integer capacity vectors of fixed dimension and totals $`Q_m\to\infty`$. Suppose $`A^{(m)}/Q_m`$ converges to a positive real vector of sum one. Evaluate (1) using the limiting coordinates and $`P=1`$. Assume no nested pair satisfies it and at least one nonempty subset has total at most $`1/3`$. The absence of a subset of total exactly $`1/3`$ makes the crossing subsets for each order constant once $`m`$ is large enough. The finitely many normalized gaps in (5) converge to positive values. Thus the margins $`\eta_m`$ are bounded below by a positive constant. The nonempty subset at or below $`1/3`$ lies strictly below $`1/3`$, so $`\sigma_m`$ grows at least proportionally to $`Q_m`$. For all sufficiently large $`m`$, condition (7) holds and $`\Gamma(A^{(m)};1,\beta)=r/(2+r-\beta/\sigma_m)`$. The formula uses the actual rounded subset sum $`\sigma_m`$. It applies to any rounding sequence with that limit.

For example, $`C=(2,2,3)`$ has $`P=7`$ and $`S=2`$. The only possible upper nested set bracketing $`P/3`$ with capacity at most $`P/2`$ is the label of capacity three. It contains no subset satisfying the second inequality in (1). At $`\beta=1/2`$, condition (2) gives $`\Gamma((2k,2k,3k);1,1/2)=2k/(10k-1)`$ for every $`k\ge53`$.

## The large-dilation formula for every integer direction with at least three labels

For completeness, suppose the base vector admits a nested pair. Take $`Q=kP`$ and $`rQ\ge\beta`$. The first cut in (4) gives $`W\le Q-B`$. Together with $`B\le2H`$ and $`W\le H`$, this gives $`R\le2+r-\beta/H`$ for $`H\le Q/3`$ and $`R\le2\beta+(rQ-\beta)/H`$ for $`H\ge Q/3`$. The first bound increases with $`H`$, and the second decreases weakly with $`H`$. At $`H=Q/3`$ both equal $`2+r-3\beta/Q`$.

If a subset has capacity $`P/3`$, the preceding partition construction attains the bound with $`\sigma=Q/3`$. Otherwise take a nested pair with totals $`s_0=C(I)\lt P/3\lt t_0=C(J)`$. Fill $`I`$ with unit-price rows, then fill $`J\setminus I`$ with rows of price $`\theta=(P/3-s_0)/(t_0-s_0)`$. All later rows have price zero. Use one comparison action on each greedy element with a label outside $`J`$, one independent comparison action for each slot of $`J`$, and independent comparison actions on the remaining $`k(P-2t_0)`$ outside slots. Give the two comparison actions associated with a first-stage row weight one, those associated with a second-stage row weight $`\theta`$, and the remaining actions weight zero. Here the weights are complementary singletons. Give each comparison column shared coverage equal to one minus its weight. The first stage can pay $`1-\theta`$ to each of the $`k(P-2s_0)`$ columns that must be priced at most $`\theta`$ in the second stage, because $`3t_0\le P+s_0`$. Before the zero-price stage, finish paying the remaining zero-weight columns out of any unused first-stage supply and the second-stage supply. Total sharing and total row supply both equal $`Q/3`$. No payment uses the same element as its recipient. Comparison actions with positive complementary weights are blocked by the end of their respective stages. The pure coverage columns have zero residual marginal after payment. This gives $`B=2Q/3`$, $`W=H=Q/3`$, and the same modular perturbation makes the schedule strict. Since $`0\lt s_0\lt P/3`$ and $`t_0\le(P+s_0)/3\lt P/2`$, there are two compatible unit complementary actions and a pure coverage column. Their marginals after the other unit action or after all the payment rows, respectively, witness the two actual curvatures.

Combining the two cases, for each integer direction $`C`$ with $`N\ge3`$, each fixed $`0\le\beta\lt 1`$, and every sufficiently large integer $`k`$,

**(9)**

```math
\begin{aligned}
S_{\mathrm{eff}}&=
\begin{cases}P/3,&\text{if (1) holds for some }I\subseteq J,\\ S,&\text{otherwise},\end{cases}\\ \frac{r}{\Gamma(kC;1,\beta)}
&=2+r-\frac{\beta}{kS_{\mathrm{eff}}},\\ \Gamma(kC;1,\beta)
&=\frac{r}{2+r}+\frac{r\beta}{(2+r)^2 S_{\mathrm{eff}}}\,\frac1k+O(k^{-2}).
\end{aligned}
```

[简体中文](dilation.zh-CN.md) · [Theorems and reproduction](REPRODUCE.md)
