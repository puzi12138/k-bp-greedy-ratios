# Exact greedy ratios at submodular curvature one for prescribed capacities

[简体中文](general.zh-CN.md) · [Four equal capacities](four-equal.md) · [Exact evaluator](endpoint-chains.py) · [Reproduction](REPRODUCE.md)

Let each element receive at most one of $`N\ge2`$ labels, with prescribed positive integer capacities $`C_1,\ldots,C_N`$ and total $`P`$. Greedy chooses a feasible action of maximum marginal gain for a normalized monotone objective $`f+g`$. The marginals of $`f`$ decrease and those of $`g`$ increase along compatible extensions. Curvature is measured on the full legal assignment domain. Write $`\Gamma(C;1,\beta)`$ for the infimum of the greedy value divided by the positive optimum over finite instances at actual curvatures $`(1,\beta)`$ and over greedy tie choices. Put $`r=1-\beta`$.

**Theorem.** For every $`0\le\beta\lt 1`$, the following finite maximum gives the exact ratio.

**(1)**

```math
\Gamma(C;1,\beta)=\frac{r}{\displaystyle\max_{\pi,T}\frac{B-\beta+rW}{H}} .
```

Here $`\pi`$ is a label order and $`T`$ is an increasing chain of integer steps specified below. Each chain uses a single scalar recursion over rational numbers determined by the capacities alone. Consequently the inverse coefficient $`r/\Gamma`$ is the upper envelope of finitely many affine functions of $`\beta`$. The bound applies to every greedy tie rule. Strict greedy instances approach it with the **same integer capacities and actual curvatures**. This includes all cases where the nested-subset criterion for attaining $`2+r-3\beta/P`$ fails. At $`\beta=1`$ the sharp ratio is zero.

For the previously unresolved region write $`K=\max_{I}\min(C(I),P-C(I))`$, where $`C(I)=\sum_{i\in I}C_i`$. When $`P\lt 3K`$ and $`0\lt \beta\lt P/(P+1)`$, the partition upper bound on $`r/\Gamma`$ is $`2+r-3\beta/P`$. Equality requires nested label sets of totals $`s,t`$ with $`s\le P/3\le t\le P/2`$ and $`3t\le P+s`$. Formula (1) gives the exact coefficient even when no such pair exists. Capacities $`(2,2,5)`$ give a four-branch example with explicit payments and dual certificates. [Three unequal capacities](unequal-example.md) · [Capacity partition criterion](../k-bp-finite-branches/alpha-one-partition.md#when-the-second-bound-is-sharp)

## Computing a candidate

Fix an order $`\pi`$, put $`c_i=C_{\pi_i}`$ and $`S_i=\sum_{j\le i}c_j`$. At each greedy step record one deadline. At a label's saturation step record another $`c_i`$ deadlines. Keep the earliest $`P`$ entries. Let $`M(v)`$ count deadlines by the **end of step** $`v`$, and let $`D`$ be the last deadline. Then

**(2)**

```math
M(v)=\min\left(P,v+\sum_{i:S_i\le v}c_i\right),\qquad D=\min\{v:M(v)=P\},\qquad M(0)=0 .
```

* If $`\max C_i\le P/2`$, keep the admissible orders and set $`L=D`$. To check admissibility, let the stage containing $`D`$ have capacity $`c`$, with total capacity $`m`$ before and $`F`$ after it. Put $`t=\min(c,P-2m)`$. Require $`F\ge t`$ if $`t\lt c`$, and $`F\ge c-1`$ if $`t=c`$.
* If some $`c\gt P/2`$, place that label last, permute the others, and set $`L=P-c`$. Still count **all** $`P`$ columns in (2).

Take each nonempty subset of $`\{1,\ldots,L\}`$ in increasing order, $`T=(t_1,\ldots,t_k)`$, with $`t_0=0`$. Write $`d_i=t_i-t_{i-1}`$ and $`h_i=P-M(t_i)`$. The row price on steps $`t_{i-1}+1,\ldots,t_i`$ is $`a_i`$, and subsequent prices are zero. Start with $`a_1=1`$. For $`k\ge2`$ compute

**(3)**

```math
a_{i+1}=\frac{h_i-d_i}{h_i}a_i\quad(1\le i\lt k-1),\qquad
a_k=\frac{h_{k-1}-d_{k-1}}{h_{k-1}-(h_k-d_k)_+}a_{k-1}.
```

Keep a chain only if $`1=a_1\gt \cdots\gt a_k\gt 0`$ (for $`k=1`$ only $`a_1=1`$ is required). The score in (1) is given by

**(4)**

```math
H=\sum_i d_i a_i,\qquad B=\sum_i[M(t_i)-M(t_{i-1})]a_i,\qquad
W=H-(d_k-h_k)_+a_k .
```

There are at most $`2^L-1`$ chains per order. Price drops may fall strictly inside a label stage. Four equal capacities $`n\ge3`$ have a branch with a drop at step $`n+1`$, in addition to the two saturation steps $`n,2n`$. [Four equal capacities](four-equal.md)

## A serial upper bound and its realizability

We use the finite serial deadline theorem. For each order it provides a table with nonincreasing row prices $`b_j`$, comparison coverage and complementarity singletons $`x_o,y_o`$, and shared weights from row $`h`$ to column $`o`$ only for $`h\lt d_o`$, where $`d_o`$ is the column deadline. A row supplies at most $`b_h`$ at curvature one, and a column receives at most $`x_o`$. At every step $`j\le d_o`$ the singleton price less the sharing already received is at most $`b_j`$. A comparison still competes **on** its deadline step. The numerator is $`r\sum_o x_o+\sum_o y_o-\beta\max_o y_o`$ and the denominator is the row-price sum. The maximum across all serial tables bounds the inverse coefficient from above, including when the original comparison contains greedy actions. The theorem realizes every admissible table by ordinary comparison actions on separate or relabelled elements. [Finite serial theorem, (S3)–(S7)](../k-bp-fixed-n-directions/serial.md)

If $`M'(v)\ge M(v)`$ at every step, the sorted deadlines in the new table are no later. Shorten the old columns to their new deadlines and discard incoming shares from that deadline onwards. Every remaining quote uses only earlier shares. The numerator is preserved, and removing unused terminal rows weakly decreases the denominator. This establishes domination for all curvature parameters in the serial theorem.

If an order is inadmissible, its last retained stage has $`m\lt c`$ and $`F\lt c`$. Indeed, in the partial-stage case $`t=c+F-m\lt c`$ and failure gives $`F\lt t`$, while the full-stage case has $`m\le F\lt c-1`$. Thus $`c`$ is uniquely largest. Move it to the end, keeping the other labels in order. Up to step $`m`$ the paths agree. From $`m`$ until $`m+c`$ the new completed capacity is at least $`m`$. At step $`m+c`$ all the other labels in the new order have completed, since $`m+F\lt m+c`$, and $`(m+c)+(m+F)=P+m\ge P`$. This proves prefix domination. If $`c\le P/2`$, the relocated list terminates before entering $`c`$; its last retained stage has a later label at least as large and is admissible. In particular, for **every** $`\alpha\in[0,1]`$, $`\beta\lt 1`$ and $`\max C_i\le P/2`$, maximizing the ordinary serial table over admissible orders is exact by the serial theorem. The recursion in (3) uses curvature one.

## Maximum sharing at fixed prices

Normalize $`b_1=1`$. For a column with deadline price $`p_o=b_{d_o}`$, write $`l_o`$ for its retained share. The column may be taken to have $`x_o=l_o,y_o=p_o`$ and $`0\le l_o\le1-p_o`$. In fact, if its old singleton sum $`s_o`$ is at least $`p_o`$, keep the earliest $`s_o-p_o`$ units paid; the original quote at the deadline supplies this much. Each earlier quote needs at most this amount. Lowering coverage to $`s_o-p_o`$ preserves $`s_o`$ and weakly increases its effective contribution. If $`s_o\lt p_o`$, use $`(x_o,y_o)=(0,p_o)`$. To account for the maximum penalty, first replace one first-step column by $`(0,1)`$. Its gain before the penalty is at least $`\beta(1-y_o)`$, which pays for any increase of the maximum. Thus the resulting penalty is $`\beta`$ and the contribution of a standardized column is $`p_o+r l_o`$.

Let $`B=\sum_o p_o`$. The maximum total $`W=\sum_o l_o`$ has the cut formula

**(5)**

```math
W=\min_{1\le e\le D}\left[\sum_{h\lt e} b_h+\sum_o (b_e-p_o)_+\right],\qquad W\le H=\sum_{h=1}^D b_h .
```

For each column select a bottom segment $`[p_o,p_o+l_o]`$ of the height interval $`[p_o,1]`$. Its portion above $`b_e`$ must have been paid before step $`e`$. This proves the upper bound. Conversely select the lowest available heights across all columns up to the right side of (5). This is possible since the first cut is the sum of all interval lengths. The selected mass above $`b_e`$ is exactly $`(W-\sum_o(b_e-p_o)_+)_+`$. Pay the selected portions from greatest to least height using successive row budgets. By (5) each required portion has been paid before the row that first quotes less than its height. In particular each column is fully paid strictly before its own deadline. These payments realize every prefix quote simultaneously. The last cut gives $`W\le H-b_D`$, so one may append $`H`$ as a redundant cut. This argument covers $`W=0`$, zero-price columns and a final row with positive price.

## A label with more than half the slots

Write $`c\gt P/2`$ and $`s=P-c`$. In any order the capacities before and after $`c`$ have totals $`m\lt c`$ and $`F\lt c`$. The same relocation proof gives prefix domination even if the old table was admissible. With $`c`$ last, the first $`s`$ rows carry $`2s`$ deadlines **in total**. Each row contributes one, with extra deadlines equal to a small label's capacity on its saturation row. For example, the first two rows for capacities $`(2,5)`$ carry one and three deadlines. The remaining $`c-s`$ rows carry one each. Clear the prices on these last rows. If their old sum was $`E`$, the deadline-price sum falls by exactly $`E`$. Cuts in (5) at $`e\le s`$ weakly increase, while the later cuts become $`H-E`$. The maximum shared weight falls by at most $`E`$, so the numerator loses at most $`(1+r)E`$.

On this same order choose unit prices on the first $`s`$ rows and zero thereafter. The $`c-s`$ later columns together can receive $`\min(s,c-s)`$ units before the drop. This gives

**(6)**

```math
R_0=2-\frac{\beta}{s}+r\frac{\min(s,c-s)}s\gt 1+r .
```

The excess is $`\beta(1-1/s)+r\min(s,c-s)/s\gt 0`$. Thus any maximizing profile with $`E\gt 0`$ would strictly improve on deletion of its tail. Its denominator after deletion stays positive because $`s\ge1`$ and $`b_1=1`$.

For a profile with the tail cleared, put one comparison action of the large label on each of the $`s`$ early greedy elements. Put the extra comparison columns of the smaller labels on independent elements, and put the remaining $`c-s`$ comparison columns on independent elements of the large label. Those last columns may stay feasible longer than their table deadlines. They have $`y_o=0`$, and all of their $`x_o=l_o`$ has been paid by the end of step $`s`$, by the quote at the first zero-price row. They have zero marginal thereafter, including the last step on which any of them can compete. The comparison uses exactly the prescribed capacities.

## Why each chain gives one recursion

At normalized prices write $`a_{k+1}=0`$ and use the positive drops $`a_i-a_{i+1}`$ as coordinates. On the support of the chain, the first cut of each platform and the appended cut are

**(7)**

```math
A_i=\sum_{j\lt i} d_j a_j+\sum_{j\ge i}h_j(a_j-a_{j+1}),\qquad
A_{k+1}=H,\qquad A_{i+1}-A_i=d_i a_i-h_i(a_i-a_{i+1}).
```

Later cuts on a positive platform are larger, since their available height term stays constant and their preceding supply grows. All cuts on a zero tail equal $`H`$. Normalize the nonnegative price drops to sum to one, and include a variable $`w`$ bounded below by $`-1`$ and above by each cut. This is a compact polytope in the full drop coordinates, with the forbidden tail drops fixed at zero when $`c\gt P/2`$. A ratio with positive denominator evaluated on a convex combination is a denominator-weighted average of its values. An optimum therefore occurs at a vertex and there $`w=W\ge0`$, since $`r\gt 0`$.

When exactly $`k`$ drops are positive, the drops and $`w`$ have dimension $`k`$ after normalization. Thus $`k`$ independent tight cut equations are necessary on that support. The final two cuts differ by $`(d_k-h_k)a_k`$. They cannot both occur in an independent tight set, because this difference either is nonzero or vanishes identically on the support. Hence all $`A_1,\ldots,A_{k-1}`$ are tight, together with $`\min(A_k,H)`$. Their differences give (3) and (4). The final denominator in (3) is positive: $`h_{k-1}\gt 0`$ and, when $`h_k\gt d_k`$, it is $`h_{k-1}-h_k+d_k\gt 0`$. The earlier denominators are positive because their endpoints precede $`D`$. Conversely every retained recursion solves exactly these equalities. Equation (5) then realizes its $`W`$. A repeated price or zero endpoint belongs to a shorter support. This proves completeness, including the case $`h_k=d_k`$ where the last two cuts coincide.

## Realizing the ratio with strict choices

Use the admissible ordinary comparison assignment of the serial theorem, or the large-label assignment above. Implement every positive payment as a separate weighted coverage resource shared by its greedy row and its comparison column. They lie on distinct elements since the payer row precedes the deadline. Give each row private coverage for its unused budget. Set the complementary weights to $`y_o=p_o`$ on the comparison and zero elsewhere, and use

**(8)**

```math
g(X)=\frac{\sum_{a\in X}y_a-\beta\max_{a\in X}y_a}{r},\qquad \max\varnothing=0 .
```

The comparison is feasible and its effective value is $`B-\beta+rW`$. Before each scheduled choice, the greedy background has complementary weight zero and each feasible comparison's residual quote is at most the scheduled price. Later greedy rows have no larger price. Fill all remaining slots with zero-price rows. Give each scheduled greedy action a positive modular bonus, strictly decreasing in the intended order, with total tending to zero. Add an independent pair of fresh compatible actions sharing a tiny coverage resource. Give the pair equal tiny complementarity singletons $`v\gt 0`$ and an extra reward $`\beta v/r`$ for choosing both. This component witnesses actual curvatures $`1,\beta`$; scale its largest marginal below the smallest bonus. The greedy value tends to $`H`$, and the optimum is at least the comparison value. Together with the all-tie lower bound this proves (1). For $`\beta=1`$ use a pure pair reward, occupy its elements greedily via other labels with vanishing modular bonuses, and calibrate coverage curvature by a still smaller independent shared pair. The ratio then tends to zero.

[Exact evaluator](endpoint-chains.py) · [Four equal capacities](four-equal.md) · [简体中文](general.zh-CN.md)
